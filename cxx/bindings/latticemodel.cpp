#include "common.h"
#include "fused_tracking.h"

#include "interactions.h"
#include "latticemap.h"
#include "latticemodel.h"
#include "ontheflymsd.h"
#include "simulationtimer.h"

void bind_latticemodel(py::module_ &m) {
    using namespace pykmclib_fused;

    py::class_<LatticeModel>(m, "LatticeModel")
        .def(py::init([](Configuration &configuration, SimulationTimer &simulation_timer,
                         const LatticeMap &lattice_map, const Interactions &interactions) {
                 return new LatticeModel(configuration, simulation_timer, lattice_map, interactions);
             }),
             py::arg("configuration"), py::arg("simulation_timer"), py::arg("lattice_map"), py::arg("interactions"),
             // The model keeps references to the configuration and the timer.
             py::keep_alive<1, 2>(), py::keep_alive<1, 3>(), py::keep_alive<1, 5>())
        .def("singleStep", &LatticeModel::singleStep)
        .def("propagateTime", &LatticeModel::propagateTime)
        .def(
            "runSteps",
            [](LatticeModel &model, const int max_steps) {
                if (max_steps < 0) {
                    throw py::value_error("max_steps must be non-negative");
                }
                // Keep the GIL held: upstream random.cpp uses process-global
                // RNG state and singleStep() may invoke Python rate callbacks.
                int done = 0;
                for (; done < max_steps; ++done) {
                    if (!can_advance(model.interactions())) {
                        break;
                    }
                    model.propagateTime();
                    model.singleStep();
                }
                return done;
            },
            py::arg("max_steps"))
        .def(
            "runStepsWithMSD",
            [](LatticeModel &model, const int max_steps, SimulationTimer &timer, OnTheFlyMSD &msd) {
                if (max_steps < 0) {
                    throw py::value_error("max_steps must be non-negative");
                }
                int done = 0;
                for (; done < max_steps; ++done) {
                    if (!can_advance(model.interactions())) {
                        break;
                    }
                    model.propagateTime();
                    model.singleStep();
                    msd.registerStep(timer.simulationTime(), model.configuration());
                }
                return done;
            },
            py::arg("max_steps"), py::arg("timer"), py::arg("msd"))
        .def(
            "runStepsFused",
            [](LatticeModel &model, const int max_steps, SimulationTimer &timer, const int start_step,
               const std::vector<OnTheFlyMSD *> &msds, const py::list &comp_specs, const py::list &event_specs) {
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

                const size_t n_types = model.configuration().typeNames().size();
                std::vector<CompTrackState> comps = unpack_comp_specs(comp_specs, n_types);
                ProcessDeltaTable delta_table;
                if (!comps.empty()) {
                    delta_table = precompute_process_deltas(model.interactions(), n_types);
                }
                std::vector<EventTrackState> events = unpack_event_specs(event_specs);

                const bool track_comp = !comps.empty();
                const bool track_events = !events.empty();
                const bool track_msd = !msds.empty();

                int done = 0;
                for (; done < max_steps; ++done) {
                    if (!can_advance(model.interactions())) {
                        break;
                    }
                    model.propagateTime();
                    model.singleStep();

                    const double now = timer.simulationTime();
                    const Configuration &config = model.configuration();

                    if (track_msd) {
                        for (OnTheFlyMSD *msd : msds) {
                            msd->registerStep(now, config);
                        }
                    }

                    const int proc = (track_comp || track_events) ? config.latestEventProcess() : -1;

                    if (track_comp) {
                        record_comp_step(comps, config, delta_table, proc, now, n_types);
                    }

                    if (track_events) {
                        record_event_step(events, proc, now, start_step + done + 1);
                    }
                }

                return py::make_tuple(done, pack_comp_out(comps), pack_event_out(events));
            },
            py::arg("max_steps"), py::arg("timer"), py::arg("start_step"), py::arg("msds"), py::arg("comp_specs"),
            py::arg("event_specs"))
        .def("interactions", &LatticeModel::interactions, py::return_value_policy::reference_internal)
        .def("configuration", &LatticeModel::configuration, py::return_value_policy::reference_internal)
        .def("latticeMap", &LatticeModel::latticeMap, py::return_value_policy::reference_internal);
}
