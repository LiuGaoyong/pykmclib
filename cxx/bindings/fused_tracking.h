#ifndef PYKMCLIB_BINDINGS_FUSED_TRACKING_H
#define PYKMCLIB_BINDINGS_FUSED_TRACKING_H

// Shared C++ helpers for fused TimeAveragedComposition and EventCounter
// tracking used by both upstream LatticeModel and RedistributingLatticeModel.

#include "common.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <vector>

#include "interactions.h"
#include "simulationtimer.h"

namespace pykmclib_fused {

inline bool can_advance(const Interactions &interactions) {
    if (interactions.totalAvailableSites() == 0) {
        return false;
    }
    const double total_rate = interactions.totalRate();
    return std::isfinite(total_rate) && total_rate > 0.0;
}

struct CompTrackState {
    double time_interval = 1.0;
    double prev_time = 0.0;
    std::vector<int> prev_counts;
    double block_start = 0.0;
    double block_time = 0.0;
    std::vector<double> block_weighted;
    double total_time = 0.0;
    std::vector<double> total_weighted;
    std::vector<std::vector<double>> new_blocks;
    std::vector<double> new_durations;
    std::vector<double> new_mid_times;
};

struct EventTrackState {
    int skip_steps = 0;
    int block_steps = 0;
    double start_time = 0.0;
    double end_time = 0.0;
    int count = 0;
    std::vector<int> tracked_procs;
    std::vector<int> proc_slot;  // maps process_number -> index in tracked_procs, or -1
    std::vector<int> per_proc_counts;
    double block_start_time = 0.0;
    int block_step_count = 0;
    int block_events = 0;
    std::vector<int> new_block_events;
    std::vector<double> new_block_durations;
};

struct ProcessDeltaTable {
    std::vector<std::vector<int>> deltas;
    std::vector<bool> valid;
};

inline std::vector<CompTrackState> unpack_comp_specs(const py::list &comp_specs, const size_t n_types) {
    std::vector<CompTrackState> comps;
    comps.reserve(comp_specs.size());
    for (py::handle item : comp_specs) {
        py::tuple spec = py::cast<py::tuple>(item);
        if (spec.size() != 8) {
            throw py::value_error("comp_specs entry must be an 8-tuple");
        }
        CompTrackState cs;
        cs.time_interval = spec[0].cast<double>();
        cs.prev_time = spec[1].cast<double>();
        cs.prev_counts = spec[2].cast<std::vector<int>>();
        cs.block_start = spec[3].cast<double>();
        cs.block_time = spec[4].cast<double>();
        cs.block_weighted = spec[5].cast<std::vector<double>>();
        cs.total_time = spec[6].cast<double>();
        cs.total_weighted = spec[7].cast<std::vector<double>>();
        if (!std::isfinite(cs.time_interval) || cs.time_interval <= 0.0) {
            throw py::value_error("composition time_interval must be finite and positive");
        }
        if (cs.prev_counts.size() != n_types || cs.block_weighted.size() != n_types ||
            cs.total_weighted.size() != n_types) {
            throw py::value_error("composition state vectors must match configuration typeNames() length");
        }
        comps.push_back(std::move(cs));
    }
    return comps;
}

inline ProcessDeltaTable precompute_process_deltas(const Interactions &interactions, const size_t n_types) {
    ProcessDeltaTable table;
    const auto &procs = interactions.processes();
    int max_proc_num = -1;
    for (Process *p : procs) {
        if (p != nullptr && p->processNumber() > max_proc_num) {
            max_proc_num = p->processNumber();
        }
    }
    if (max_proc_num < 0) {
        return table;
    }
    const auto sz = static_cast<size_t>(max_proc_num + 1);
    table.deltas.assign(sz, std::vector<int>(n_types, 0));
    table.valid.assign(sz, false);
    std::vector<bool> duplicate_pnum(sz, false);
    for (Process *p : procs) {
        if (p == nullptr || p->processNumber() < 0) {
            continue;
        }
        const auto pnum = static_cast<size_t>(p->processNumber());
        if (table.valid[pnum] || duplicate_pnum[pnum]) {
            duplicate_pnum[pnum] = true;
            table.valid[pnum] = false;
            continue;
        }
        auto &delta = table.deltas[pnum];
        for (const auto &entry : p->processMatchList()) {
            const TypeBucket &upd = entry.update_types;
            int abs_sum = 0;
            for (int k = 0; k < upd.size(); ++k) {
                abs_sum += std::abs(upd[k]);
            }
            if (abs_sum > 0 && !(upd[0] > 0)) {
                const size_t lim = std::min(n_types, static_cast<size_t>(upd.size()));
                for (size_t k = 0; k < lim; ++k) {
                    delta[k] += upd[static_cast<int>(k)];
                }
            }
        }
        table.valid[pnum] = true;
    }
    return table;
}

inline std::vector<EventTrackState> unpack_event_specs(const py::list &event_specs) {
    std::vector<EventTrackState> events;
    events.reserve(event_specs.size());
    for (py::handle item : event_specs) {
        py::tuple spec = py::cast<py::tuple>(item);
        if (spec.size() != 10) {
            throw py::value_error("event_specs entry must be a 10-tuple");
        }
        EventTrackState es;
        es.skip_steps = spec[0].cast<int>();
        es.block_steps = spec[1].cast<int>();
        es.start_time = spec[2].cast<double>();
        es.end_time = spec[3].cast<double>();
        es.count = spec[4].cast<int>();
        es.tracked_procs = spec[5].cast<std::vector<int>>();
        es.per_proc_counts = spec[6].cast<std::vector<int>>();
        es.block_start_time = spec[7].cast<double>();
        es.block_step_count = spec[8].cast<int>();
        es.block_events = spec[9].cast<int>();
        if (es.tracked_procs.size() != es.per_proc_counts.size()) {
            throw py::value_error("tracked_procs and per_proc_counts must have equal length");
        }
        int max_tracked = -1;
        for (int pid : es.tracked_procs) {
            if (pid > max_tracked) {
                max_tracked = pid;
            }
        }
        if (max_tracked >= 0) {
            es.proc_slot.assign(static_cast<size_t>(max_tracked + 1), -1);
            for (size_t idx = 0; idx < es.tracked_procs.size(); ++idx) {
                const int pid = es.tracked_procs[idx];
                if (pid >= 0) {
                    es.proc_slot[static_cast<size_t>(pid)] = static_cast<int>(idx);
                }
            }
        }
        events.push_back(std::move(es));
    }
    return events;
}

inline void record_comp_step(std::vector<CompTrackState> &comps, const Configuration &config,
                             const ProcessDeltaTable &delta_table, const int proc, const double now,
                             const size_t n_types) {
    const bool use_delta =
        proc >= 0 && static_cast<size_t>(proc) < delta_table.valid.size() && delta_table.valid[static_cast<size_t>(proc)];
    std::vector<int> fallback_counts;
    if (!use_delta) {
        fallback_counts = config.particlesPerType();
    }
    for (auto &cs : comps) {
        const double dt = now - cs.prev_time;
        if (dt > 0.0) {
            for (size_t t = 0; t < n_types; ++t) {
                const double contrib = static_cast<double>(cs.prev_counts[t]) * dt;
                cs.block_weighted[t] += contrib;
                cs.total_weighted[t] += contrib;
            }
            cs.block_time += dt;
            cs.total_time += dt;
        }
        if (cs.block_time >= cs.time_interval) {
            const double inv_bt = 1.0 / cs.block_time;
            std::vector<double> block_avg(n_types);
            for (size_t t = 0; t < n_types; ++t) {
                block_avg[t] = cs.block_weighted[t] * inv_bt;
                cs.block_weighted[t] = 0.0;
            }
            cs.new_blocks.push_back(std::move(block_avg));
            cs.new_durations.push_back(cs.block_time);
            cs.new_mid_times.push_back(0.5 * (cs.block_start + now));
            cs.block_start = now;
            cs.block_time = 0.0;
        }
        cs.prev_time = now;
        if (use_delta) {
            const auto &delta = delta_table.deltas[static_cast<size_t>(proc)];
            for (size_t t = 0; t < n_types; ++t) {
                cs.prev_counts[t] += delta[t];
            }
        } else {
            cs.prev_counts = fallback_counts;
        }
    }
}

inline void record_event_step(std::vector<EventTrackState> &events, const int proc, const double now,
                              const int cur_step) {
    for (auto &es : events) {
        if (cur_step <= es.skip_steps) {
            es.start_time = now;
            es.end_time = now;
            es.block_start_time = now;
            continue;
        }
        es.end_time = now;
        if (proc >= 0 && static_cast<size_t>(proc) < es.proc_slot.size()) {
            const int slot = es.proc_slot[static_cast<size_t>(proc)];
            if (slot >= 0) {
                es.count += 1;
                es.per_proc_counts[static_cast<size_t>(slot)] += 1;
                es.block_events += 1;
            }
        }
        if (es.block_steps > 0) {
            es.block_step_count += 1;
            if (es.block_step_count >= es.block_steps) {
                const double bdt = now - es.block_start_time;
                if (bdt > 0.0) {
                    es.new_block_events.push_back(es.block_events);
                    es.new_block_durations.push_back(bdt);
                }
                es.block_start_time = now;
                es.block_step_count = 0;
                es.block_events = 0;
            }
        }
    }
}

inline py::list pack_comp_out(std::vector<CompTrackState> &comps) {
    py::list comp_out;
    for (auto &cs : comps) {
        comp_out.append(py::make_tuple(cs.prev_time, cs.prev_counts, cs.block_start, cs.block_time,
                                       cs.block_weighted, cs.total_time, cs.total_weighted, cs.new_blocks,
                                       cs.new_durations, cs.new_mid_times));
    }
    return comp_out;
}

inline py::list pack_event_out(std::vector<EventTrackState> &events) {
    py::list event_out;
    for (auto &es : events) {
        event_out.append(py::make_tuple(es.start_time, es.end_time, es.count, es.per_proc_counts,
                                        es.block_start_time, es.block_step_count, es.block_events,
                                        es.new_block_events, es.new_block_durations));
    }
    return event_out;
}

}  // namespace pykmclib_fused

#endif  // PYKMCLIB_BINDINGS_FUSED_TRACKING_H
