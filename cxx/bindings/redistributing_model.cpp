#include "common.h"
#include "fused_tracking.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

#include "interactions.h"
#include "latticemap.h"
#include "matcher.h"
#include "ontheflymsd.h"
#include "simulationtimer.h"

namespace {

// Redistribution mode codes shared with Python RandomRedistribution.
constexpr int kModeSites = 0;
constexpr int kModeAdsorbates = 1;
constexpr int kModeAdsorbatesToVacancies = 2;

// Unbiased uniform integer in [0, bound) using std::mt19937_64.
// Identical across libstdc++, libc++, and MSVC STL for MPI reproducibility.
inline size_t uniform_index(std::mt19937_64 &rng, const size_t bound) {
    if (bound <= 1) {
        return 0;
    }
    const auto b = static_cast<std::uint64_t>(bound);
    const std::uint64_t threshold = (0ULL - b) % b;
    while (true) {
        const std::uint64_t r = rng();
        if (r >= threshold) {
            return static_cast<size_t>(r % b);
        }
    }
}

// Uniform double in [0, 1) with 53-bit precision, cross-platform bit-identical.
inline double uniform_unit(std::mt19937_64 &rng) {
    return static_cast<double>(rng() >> 11) * (1.0 / 9007199254740992.0);
}

// Unbiased stochastic rounding of `fraction * count`.
inline size_t stochastic_round(const double fraction, const size_t count, std::mt19937_64 &rng) {
    if (count == 0 || fraction <= 0.0) {
        return 0;
    }
    if (fraction >= 1.0) {
        return count;
    }
    const double exact = fraction * static_cast<double>(count);
    const auto base = static_cast<size_t>(std::floor(exact));
    const double rem = exact - static_cast<double>(base);
    size_t k = base + (uniform_unit(rng) < rem ? 1U : 0U);
    if (k > count) {
        k = count;
    }
    return k;
}

inline bool is_masked_bucket(const TypeBucket &tb, const std::vector<std::uint8_t> &mask) {
    bool has_any = false;
    const int n = tb.size();
    for (int t = 0; t < n; ++t) {
        if (tb[t] > 0) {
            has_any = true;
            if (static_cast<size_t>(t) >= mask.size() || mask[static_cast<size_t>(t)] == 0) {
                return false;
            }
        }
    }
    return has_any;
}

// Lightweight Process subclass using only upstream protected members so we can
// mutate single-site buckets through public Configuration::performBucketProcess
// and restore latestEventProcess / latestEventSite without touching upstream C++.
class SiteMutatorProcess : public Process {
public:
    explicit SiteMutatorProcess(const int n_types) : Process() {
        cache_rate_ = false;
        process_number_ = 0;
        range_ = 1;
        rate_ = 0.0;
        cutoff_ = 0.0;
        bucket_process_ = true;
        total_rate_ = 0.0;

        ProcessBucketMatchListEntry entry;
        entry.has_move_coordinate = false;
        entry.index = -1;
        entry.move_cell_i = 0;
        entry.move_cell_j = 0;
        entry.move_cell_k = 0;
        entry.move_basis = 0;
        entry.distance = 0.0;
        entry.coordinate = Coordinate(0.0, 0.0, 0.0);
        entry.move_coordinate = Coordinate(0.0, 0.0, 0.0);
        entry.match_types = TypeBucket(n_types);
        entry.update_types = TypeBucket(n_types);

        match_list_.push_back(entry);
        affected_indices_.assign(1, 0);
    }

    void setDelta(const TypeBucket &from_bucket, const TypeBucket &to_bucket) {
        TypeBucket &upd = match_list_[0].update_types;
        const int n = upd.size();
        for (int t = 0; t < n; ++t) {
            upd[t] = to_bucket[t] - from_bucket[t];
        }
    }

    void setRestore(const int proc_num) {
        process_number_ = proc_num;
        TypeBucket &upd = match_list_[0].update_types;
        const int n = upd.size();
        for (int t = 0; t < n; ++t) {
            upd[t] = 0;
        }
    }
};

struct RedistSpec {
    int mode = kModeSites;
    double fraction = 0.05;
    std::vector<std::uint8_t> empty_mask;
    std::vector<std::uint8_t> allowed_mask;
    bool has_allowed_filter = false;
    std::vector<std::uint8_t> basis_mask;
};

class RedistributingLatticeModel {
public:
    RedistributingLatticeModel(Configuration &configuration, SimulationTimer &simulation_timer,
                               const LatticeMap &lattice_map, const Interactions &interactions)
        : configuration_(configuration),
          simulation_timer_(simulation_timer),
          lattice_map_(lattice_map),
          interactions_(interactions),
          matcher_(configuration.coordinates().size(), interactions.processes().size()),
          mutator_(static_cast<int>(configuration.typeNames().size())),
          rng_(0x9E3779B97F4A7C15ULL) {
        const auto &type_names = configuration_.typeNames();
        if (type_names.empty() || type_names[0] != "*") {
            throw py::value_error(
                "RedistributingLatticeModel requires standard KMCLib possible_types with wildcard '*' at index 0");
        }

        const size_t n_sites = configuration_.elements().size();
        calculateInitialMatching();
        interactions_.updateProbabilityTable();

        // Verify that site_match_list[0].index == site for every lattice site
        // (guaranteed for non-overlapping lattice sites after initMatchLists).
        for (size_t s = 0; s < n_sites; ++s) {
            const auto &ml = configuration_.configMatchList(static_cast<int>(s));
            if (ml.empty() || ml[0].index != static_cast<int>(s)) {
                throw py::value_error(
                    "RedistributingLatticeModel requires every site to be the first entry in its own match list");
            }
        }

        // Pre-group lattice indices by basis site so redistribution preserves
        // sublattice occupancy on multi-basis crystals.
        const int n_basis = lattice_map_.nBasis();
        basis_groups_.assign(static_cast<size_t>(std::max(1, n_basis)), {});
        for (size_t s = 0; s < n_sites; ++s) {
            const int b = lattice_map_.basisSiteFromIndex(static_cast<int>(s));
            basis_groups_[static_cast<size_t>(b)].push_back(static_cast<int>(s));
        }

        neigh_stamp_.assign(n_sites, 0U);
        dst_stamp_.assign(n_sites, 0U);
    }

    void seedRedistribution(const std::uint64_t seed) { rng_.seed(seed); }

    void propagateTime() { simulation_timer_.propagateTime(interactions_.totalRate()); }

    void singleStep() {
        Process &process = (*interactions_.pickProcess());
        const int site_index = process.pickSite();
        configuration_.performBucketProcess(process, site_index, lattice_map_);
        rematchFromAffected(process.affectedIndices(), {});
    }

    int runSteps(const int max_steps) {
        if (max_steps < 0) {
            throw py::value_error("max_steps must be non-negative");
        }
        int done = 0;
        for (; done < max_steps; ++done) {
            if (!pykmclib_fused::can_advance(interactions_)) {
                break;
            }
            propagateTime();
            singleStep();
        }
        return done;
    }

    int runStepsWithMSD(const int max_steps, SimulationTimer &timer, OnTheFlyMSD &msd) {
        if (max_steps < 0) {
            throw py::value_error("max_steps must be non-negative");
        }
        int done = 0;
        for (; done < max_steps; ++done) {
            if (!pykmclib_fused::can_advance(interactions_)) {
                break;
            }
            propagateTime();
            singleStep();
            msd.registerStep(timer.simulationTime(), configuration_);
        }
        return done;
    }

    py::tuple runStepsFused(const int max_steps, SimulationTimer &timer, const int start_step,
                            const std::vector<OnTheFlyMSD *> &msds, const py::list &comp_specs,
                            const py::list &event_specs) {
        using namespace pykmclib_fused;

        if (max_steps < 0) {
            throw py::value_error("max_steps must be non-negative");
        }
        if (start_step < 0) {
            throw py::value_error("start_step must be non-negative");
        }
        for (OnTheFlyMSD *msd : msds) {
            if (msd == nullptr) {
                throw py::value_error("msds entries must not be None");
            }
        }
        const size_t n_types = configuration_.typeNames().size();
        std::vector<CompTrackState> comps = unpack_comp_specs(comp_specs, n_types);
        ProcessDeltaTable delta_table;
        if (!comps.empty()) {
            delta_table = precompute_process_deltas(interactions_, n_types);
        }
        std::vector<EventTrackState> events = unpack_event_specs(event_specs);

        const bool track_comp = !comps.empty();
        const bool track_events = !events.empty();
        const bool track_msd = !msds.empty();

        int done = 0;
        for (; done < max_steps; ++done) {
            if (!can_advance(interactions_)) {
                break;
            }
            propagateTime();
            singleStep();
            const double now = timer.simulationTime();
            if (track_msd) {
                for (OnTheFlyMSD *msd : msds) {
                    msd->registerStep(now, configuration_);
                }
            }
            const int proc = (track_comp || track_events) ? configuration_.latestEventProcess() : -1;
            if (track_comp) {
                record_comp_step(comps, configuration_, delta_table, proc, now, n_types);
            }
            if (track_events) {
                record_event_step(events, proc, now, start_step + done + 1);
            }
        }
        return py::make_tuple(done, pack_comp_out(comps), pack_event_out(events));
    }

    const Interactions &interactions() const { return interactions_; }
    const Configuration &configuration() const { return configuration_; }
    const LatticeMap &latticeMap() const { return lattice_map_; }

    RedistSpec compileSpec(const double fraction, const int mode, const std::vector<int> &empty_type_ids,
                           const std::vector<int> &allowed_type_ids, const std::vector<int> &allowed_basis_sites) const {
        if (!std::isfinite(fraction) || fraction <= 0.0 || fraction > 1.0) {
            throw py::value_error("redistribution fraction must be in (0.0, 1.0]");
        }
        if (mode != kModeSites && mode != kModeAdsorbates && mode != kModeAdsorbatesToVacancies) {
            throw py::value_error("invalid redistribution mode code");
        }
        const size_t n_types = configuration_.typeNames().size();
        const size_t n_basis = basis_groups_.size();

        RedistSpec spec;
        spec.mode = mode;
        spec.fraction = fraction;
        spec.empty_mask.assign(n_types, 0U);
        for (int tid : empty_type_ids) {
            if (tid <= 0 || static_cast<size_t>(tid) >= n_types) {
                throw py::value_error("empty_type_ids contains an out-of-range or wildcard type id");
            }
            spec.empty_mask[static_cast<size_t>(tid)] = 1U;
        }
        if ((mode == kModeAdsorbates || mode == kModeAdsorbatesToVacancies) && empty_type_ids.empty()) {
            throw py::value_error("adsorbates redistribution modes require at least one empty_species type id");
        }

        spec.allowed_mask.assign(n_types, 0U);
        if (!allowed_type_ids.empty()) {
            spec.has_allowed_filter = true;
            for (int tid : allowed_type_ids) {
                if (tid <= 0 || static_cast<size_t>(tid) >= n_types) {
                    throw py::value_error("allowed_type_ids contains an out-of-range or wildcard type id");
                }
                spec.allowed_mask[static_cast<size_t>(tid)] = 1U;
            }
        }

        spec.basis_mask.assign(n_basis, allowed_basis_sites.empty() ? 1U : 0U);
        for (int b : allowed_basis_sites) {
            if (b < 0 || static_cast<size_t>(b) >= n_basis) {
                throw py::value_error("allowed_basis_sites contains an out-of-range basis index");
            }
            spec.basis_mask[static_cast<size_t>(b)] = 1U;
        }
        return spec;
    }

    int redistribute(const double fraction, const int mode, const std::vector<int> &empty_type_ids,
                     const std::vector<int> &allowed_type_ids, const std::vector<int> &allowed_basis_sites) {
        const RedistSpec spec =
            compileSpec(fraction, mode, empty_type_ids, allowed_type_ids, allowed_basis_sites);
        const int saved_proc = configuration_.latestEventProcess();
        const int saved_site = configuration_.latestEventSite();
        const int n_changed = applyRedistributionInPlace(spec);
        if (n_changed > 0) {
            restoreLatestEvent(saved_proc, saved_site);
            rematchFromAffected(moved_sites_, {});
        }
        return n_changed;
    }

    int runStepsRedistributed(const int max_steps, const int start_step, const int interval, const double fraction,
                              const int mode, const std::vector<int> &empty_type_ids,
                              const std::vector<int> &allowed_type_ids, const std::vector<int> &allowed_basis_sites) {
        if (max_steps < 0) {
            throw py::value_error("max_steps must be non-negative");
        }
        if (start_step < 0) {
            throw py::value_error("start_step must be non-negative");
        }
        if (interval < 1) {
            throw py::value_error("redistribution interval must be >= 1");
        }
        const RedistSpec spec =
            compileSpec(fraction, mode, empty_type_ids, allowed_type_ids, allowed_basis_sites);

        int done = 0;
        for (; done < max_steps; ++done) {
            if (!pykmclib_fused::can_advance(interactions_)) {
                break;
            }
            propagateTime();

            Process &process = (*interactions_.pickProcess());
            const int site_index = process.pickSite();
            configuration_.performBucketProcess(process, site_index, lattice_map_);

            const int cur_step = start_step + done + 1;
            if (cur_step % interval == 0) {
                const int saved_proc = configuration_.latestEventProcess();
                const int saved_site = configuration_.latestEventSite();
                const int n_changed = applyRedistributionInPlace(spec);
                if (n_changed > 0) {
                    restoreLatestEvent(saved_proc, saved_site);
                    rematchFromAffected(process.affectedIndices(), moved_sites_);
                } else {
                    rematchFromAffected(process.affectedIndices(), {});
                }
            } else {
                rematchFromAffected(process.affectedIndices(), {});
            }
        }
        return done;
    }

    py::tuple runStepsFusedRedistributed(const int max_steps, SimulationTimer &timer, const int start_step,
                                         const py::list &comp_specs, const py::list &event_specs, const int interval,
                                         const double fraction, const int mode, const std::vector<int> &empty_type_ids,
                                         const std::vector<int> &allowed_type_ids,
                                         const std::vector<int> &allowed_basis_sites) {
        using namespace pykmclib_fused;

        if (max_steps < 0) {
            throw py::value_error("max_steps must be non-negative");
        }
        if (start_step < 0) {
            throw py::value_error("start_step must be non-negative");
        }
        if (interval < 1) {
            throw py::value_error("redistribution interval must be >= 1");
        }
        const RedistSpec spec =
            compileSpec(fraction, mode, empty_type_ids, allowed_type_ids, allowed_basis_sites);

        const size_t n_types = configuration_.typeNames().size();
        std::vector<CompTrackState> comps = unpack_comp_specs(comp_specs, n_types);
        ProcessDeltaTable delta_table;
        if (!comps.empty()) {
            delta_table = precompute_process_deltas(interactions_, n_types);
        }
        std::vector<EventTrackState> events = unpack_event_specs(event_specs);

        const bool track_comp = !comps.empty();
        const bool track_events = !events.empty();

        int done = 0;
        for (; done < max_steps; ++done) {
            if (!can_advance(interactions_)) {
                break;
            }
            propagateTime();

            Process &process = (*interactions_.pickProcess());
            const int site_index = process.pickSite();
            configuration_.performBucketProcess(process, site_index, lattice_map_);

            const double now = timer.simulationTime();
            const int proc = configuration_.latestEventProcess();
            const int saved_site = configuration_.latestEventSite();
            const int cur_step = start_step + done + 1;

            // Record observables from the true KMC event before redistribution
            // (redistribution strictly preserves particlesPerType()).
            if (track_comp) {
                record_comp_step(comps, configuration_, delta_table, proc, now, n_types);
            }
            if (track_events) {
                record_event_step(events, proc, now, cur_step);
            }

            if (cur_step % interval == 0) {
                const int n_changed = applyRedistributionInPlace(spec);
                if (n_changed > 0) {
                    restoreLatestEvent(proc, saved_site);
                    rematchFromAffected(process.affectedIndices(), moved_sites_);
                } else {
                    rematchFromAffected(process.affectedIndices(), {});
                }
            } else {
                rematchFromAffected(process.affectedIndices(), {});
            }
        }

        return py::make_tuple(done, pack_comp_out(comps), pack_event_out(events));
    }

private:
    void calculateInitialMatching() {
        configuration_.initMatchLists(lattice_map_, interactions_.maxRange());
        interactions_.clearMatching();
        interactions_.updateProcessMatchLists(configuration_, lattice_map_);
        std::vector<int> indices(configuration_.elements().size());
        std::iota(indices.begin(), indices.end(), 0);
        matcher_.calculateMatching(interactions_, configuration_, lattice_map_, indices);
    }

    inline std::uint32_t nextStamp(std::vector<std::uint32_t> &stamps, std::uint32_t &gen) {
        ++gen;
        if (gen == 0U) {
            std::fill(stamps.begin(), stamps.end(), 0U);
            gen = 1U;
        }
        return gen;
    }

    void writeSiteBucket(const int site, const TypeBucket &target) {
        const TypeBucket &current = configuration_.types()[static_cast<size_t>(site)];
        if (current == target) {
            return;
        }
        mutator_.setDelta(current, target);
        configuration_.performBucketProcess(mutator_, site, lattice_map_);
        moved_sites_.push_back(site);
    }

    void restoreLatestEvent(const int saved_proc, const int saved_site) {
        const int n_sites = static_cast<int>(configuration_.elements().size());
        if (n_sites <= 0) {
            return;
        }
        const int safe_site = (saved_site >= 0 && saved_site < n_sites) ? saved_site : 0;
        mutator_.setRestore(saved_proc);
        configuration_.performBucketProcess(mutator_, safe_site, lattice_map_);
    }

    // Collect unique neighbors of primary U secondary in O(M * z) using cached
    // symmetric configMatchList entries, then execute a single Matcher update.
    void rematchFromAffected(const std::vector<int> &primary, const std::vector<int> &secondary) {
        const std::uint32_t gen = nextStamp(neigh_stamp_, neigh_gen_);
        affected_buf_.clear();
        auto collect = [&](const std::vector<int> &sites) {
            for (const int s : sites) {
                const auto &ml = configuration_.configMatchList(s);
                for (const auto &entry : ml) {
                    const int idx = entry.index;
                    if (neigh_stamp_[static_cast<size_t>(idx)] != gen) {
                        neigh_stamp_[static_cast<size_t>(idx)] = gen;
                        affected_buf_.push_back(idx);
                    }
                }
            }
        };
        collect(primary);
        collect(secondary);

        if (!affected_buf_.empty()) {
            matcher_.calculateMatching(interactions_, configuration_, lattice_map_, affected_buf_);
        }
        interactions_.updateProbabilityTable();
    }

    int applyRedistributionInPlace(const RedistSpec &spec) {
        moved_sites_.clear();
        const auto &types = configuration_.types();

        for (size_t b = 0; b < basis_groups_.size(); ++b) {
            if (spec.basis_mask[b] == 0U) {
                continue;
            }
            const auto &group = basis_groups_[b];
            if (group.size() < 2) {
                continue;
            }

            if (spec.mode == kModeSites) {
                applyModeSites(group, types, spec);
            } else if (spec.mode == kModeAdsorbates) {
                applyModeAdsorbates(group, types, spec);
            } else {
                applyModeAdsorbatesToVacancies(group, types, spec);
            }
        }
        return static_cast<int>(moved_sites_.size());
    }

    void applyModeSites(const std::vector<int> &group, const std::vector<TypeBucket> &types, const RedistSpec &spec) {
        cand_buf_.clear();
        if (!spec.has_allowed_filter) {
            cand_buf_ = group;
        } else {
            for (const int s : group) {
                if (is_masked_bucket(types[static_cast<size_t>(s)], spec.allowed_mask)) {
                    cand_buf_.push_back(s);
                }
            }
        }
        const size_t n = cand_buf_.size();
        const size_t k = stochastic_round(spec.fraction, n, rng_);
        if (k < 2) {
            return;
        }

        // Partial Fisher-Yates to sample k distinct sites uniformly.
        for (size_t i = 0; i < k; ++i) {
            const size_t j = i + uniform_index(rng_, n - i);
            std::swap(cand_buf_[i], cand_buf_[j]);
        }

        src_buckets_.clear();
        src_buckets_.reserve(k);
        for (size_t i = 0; i < k; ++i) {
            src_buckets_.push_back(types[static_cast<size_t>(cand_buf_[i])]);
        }

        perm_buf_.resize(k);
        std::iota(perm_buf_.begin(), perm_buf_.end(), 0U);
        for (size_t i = k - 1; i > 0; --i) {
            const size_t j = uniform_index(rng_, i + 1);
            std::swap(perm_buf_[i], perm_buf_[j]);
        }

        for (size_t i = 0; i < k; ++i) {
            writeSiteBucket(cand_buf_[i], src_buckets_[perm_buf_[i]]);
        }
    }

    void applyModeAdsorbates(const std::vector<int> &group, const std::vector<TypeBucket> &types,
                             const RedistSpec &spec) {
        occ_buf_.clear();
        empty_buf_.clear();
        for (const int s : group) {
            const TypeBucket &tb = types[static_cast<size_t>(s)];
            if (is_masked_bucket(tb, spec.empty_mask)) {
                empty_buf_.push_back(s);
            } else if (!spec.has_allowed_filter || is_masked_bucket(tb, spec.allowed_mask)) {
                occ_buf_.push_back(s);
            }
        }

        const size_t n_occ = occ_buf_.size();
        const size_t n_empty = empty_buf_.size();
        const size_t k = stochastic_round(spec.fraction, n_occ, rng_);
        if (k == 0 || (n_empty == 0 && k < 2)) {
            return;
        }

        // Sample k distinct occupied sites uniformly into occ_buf_[0..k-1].
        for (size_t i = 0; i < k; ++i) {
            const size_t j = i + uniform_index(rng_, n_occ - i);
            std::swap(occ_buf_[i], occ_buf_[j]);
        }

        src_buckets_.clear();
        src_buckets_.reserve(k);
        for (size_t i = 0; i < k; ++i) {
            src_buckets_.push_back(types[static_cast<size_t>(occ_buf_[i])]);
        }

        // Form virtual pool P = empty U occ[0..k-1] and sample k distinct
        // target positions in uniform random order in O(k) time.
        empty_buf_.insert(empty_buf_.end(), occ_buf_.begin(), occ_buf_.begin() + static_cast<std::ptrdiff_t>(k));
        const size_t pool_size = n_empty + k;
        for (size_t i = 0; i < k; ++i) {
            const size_t j = i + uniform_index(rng_, pool_size - i);
            std::swap(empty_buf_[i], empty_buf_[j]);
        }

        // Stamp S = occ[0..k-1] and D = empty_buf_[0..k-1] to identify D \ S
        // and S \ D in O(k) time, preserving exact counts even with multiple
        // empty-site species.
        const std::uint32_t s_gen = nextStamp(dst_stamp_, dst_gen_);
        for (size_t i = 0; i < k; ++i) {
            dst_stamp_[static_cast<size_t>(occ_buf_[i])] = s_gen;
        }

        empty_buckets_.clear();
        for (size_t i = 0; i < k; ++i) {
            const int d = empty_buf_[i];
            if (dst_stamp_[static_cast<size_t>(d)] != s_gen) {
                empty_buckets_.push_back(types[static_cast<size_t>(d)]);
            }
        }

        const std::uint32_t d_gen = nextStamp(dst_stamp_, dst_gen_);
        for (size_t i = 0; i < k; ++i) {
            dst_stamp_[static_cast<size_t>(empty_buf_[i])] = d_gen;
        }

        vacated_buf_.clear();
        vacated_buf_.reserve(empty_buckets_.size());
        for (size_t i = 0; i < k; ++i) {
            const int s = occ_buf_[i];
            if (dst_stamp_[static_cast<size_t>(s)] != d_gen) {
                vacated_buf_.push_back(s);
            }
        }

        // Write vacated sites (S \ D) with the exact displaced empty buckets,
        // and target sites (D) with the chosen adsorbate buckets.
        for (size_t r = 0; r < vacated_buf_.size(); ++r) {
            writeSiteBucket(vacated_buf_[r], empty_buckets_[r]);
        }
        for (size_t i = 0; i < k; ++i) {
            writeSiteBucket(empty_buf_[i], src_buckets_[i]);
        }
    }

    void applyModeAdsorbatesToVacancies(const std::vector<int> &group, const std::vector<TypeBucket> &types,
                                        const RedistSpec &spec) {
        occ_buf_.clear();
        empty_buf_.clear();
        for (const int s : group) {
            const TypeBucket &tb = types[static_cast<size_t>(s)];
            if (is_masked_bucket(tb, spec.empty_mask)) {
                empty_buf_.push_back(s);
            } else if (!spec.has_allowed_filter || is_masked_bucket(tb, spec.allowed_mask)) {
                occ_buf_.push_back(s);
            }
        }

        const size_t n_occ = occ_buf_.size();
        const size_t n_empty = empty_buf_.size();
        const size_t k = stochastic_round(spec.fraction, n_occ, rng_);
        const size_t m = std::min(k, n_empty);
        if (m == 0) {
            return;
        }

        for (size_t i = 0; i < m; ++i) {
            const size_t j = i + uniform_index(rng_, n_occ - i);
            std::swap(occ_buf_[i], occ_buf_[j]);
        }
        for (size_t i = 0; i < m; ++i) {
            const size_t j = i + uniform_index(rng_, n_empty - i);
            std::swap(empty_buf_[i], empty_buf_[j]);
        }

        src_buckets_.clear();
        src_buckets_.reserve(m);
        empty_buckets_.clear();
        empty_buckets_.reserve(m);
        for (size_t i = 0; i < m; ++i) {
            src_buckets_.push_back(types[static_cast<size_t>(occ_buf_[i])]);
            empty_buckets_.push_back(types[static_cast<size_t>(empty_buf_[i])]);
        }
        for (size_t i = 0; i < m; ++i) {
            writeSiteBucket(occ_buf_[i], empty_buckets_[i]);
            writeSiteBucket(empty_buf_[i], src_buckets_[i]);
        }
    }

    Configuration &configuration_;
    SimulationTimer &simulation_timer_;
    LatticeMap lattice_map_;
    Interactions interactions_;
    Matcher matcher_;
    SiteMutatorProcess mutator_;
    std::mt19937_64 rng_;

    std::vector<std::vector<int>> basis_groups_;
    std::vector<std::uint32_t> neigh_stamp_;
    std::uint32_t neigh_gen_ = 0U;
    std::vector<std::uint32_t> dst_stamp_;
    std::uint32_t dst_gen_ = 0U;

    // Reusable scratch buffers to keep per-step heap allocations at zero.
    std::vector<int> moved_sites_;
    std::vector<int> affected_buf_;
    std::vector<int> cand_buf_;
    std::vector<int> occ_buf_;
    std::vector<int> empty_buf_;
    std::vector<int> vacated_buf_;
    std::vector<size_t> perm_buf_;
    std::vector<TypeBucket> src_buckets_;
    std::vector<TypeBucket> empty_buckets_;
};

}  // namespace

void bind_redistributing_model(py::module_ &m) {
    py::class_<RedistributingLatticeModel>(m, "RedistributingLatticeModel")
        .def(py::init([](Configuration &configuration, SimulationTimer &simulation_timer,
                         const LatticeMap &lattice_map, const Interactions &interactions) {
                 return new RedistributingLatticeModel(configuration, simulation_timer, lattice_map, interactions);
             }),
             py::arg("configuration"), py::arg("simulation_timer"), py::arg("lattice_map"), py::arg("interactions"),
             py::keep_alive<1, 2>(), py::keep_alive<1, 3>(), py::keep_alive<1, 5>())
        .def("seedRedistribution", &RedistributingLatticeModel::seedRedistribution, py::arg("seed"))
        .def("singleStep", &RedistributingLatticeModel::singleStep)
        .def("propagateTime", &RedistributingLatticeModel::propagateTime)
        .def("runSteps", &RedistributingLatticeModel::runSteps, py::arg("max_steps"))
        .def("runStepsWithMSD", &RedistributingLatticeModel::runStepsWithMSD, py::arg("max_steps"), py::arg("timer"),
             py::arg("msd"))
        .def("runStepsFused", &RedistributingLatticeModel::runStepsFused, py::arg("max_steps"), py::arg("timer"),
             py::arg("start_step"), py::arg("msds"), py::arg("comp_specs"), py::arg("event_specs"))
        .def("redistribute", &RedistributingLatticeModel::redistribute, py::arg("fraction"), py::arg("mode"),
             py::arg("empty_type_ids"), py::arg("allowed_type_ids"), py::arg("allowed_basis_sites"))
        .def("runStepsRedistributed", &RedistributingLatticeModel::runStepsRedistributed, py::arg("max_steps"),
             py::arg("start_step"), py::arg("interval"), py::arg("fraction"), py::arg("mode"),
             py::arg("empty_type_ids"), py::arg("allowed_type_ids"), py::arg("allowed_basis_sites"))
        .def("runStepsFusedRedistributed", &RedistributingLatticeModel::runStepsFusedRedistributed,
             py::arg("max_steps"), py::arg("timer"), py::arg("start_step"), py::arg("comp_specs"),
             py::arg("event_specs"), py::arg("interval"), py::arg("fraction"), py::arg("mode"),
             py::arg("empty_type_ids"), py::arg("allowed_type_ids"), py::arg("allowed_basis_sites"))
        .def("interactions", &RedistributingLatticeModel::interactions, py::return_value_policy::reference_internal)
        .def("configuration", &RedistributingLatticeModel::configuration, py::return_value_policy::reference_internal)
        .def("latticeMap", &RedistributingLatticeModel::latticeMap, py::return_value_policy::reference_internal);
}
