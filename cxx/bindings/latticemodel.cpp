#include "common.h"

#include "interactions.h"
#include "latticemap.h"
#include "latticemodel.h"
#include "ontheflymsd.h"
#include "simulationtimer.h"

void bind_latticemodel(py::module_ &m) {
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
                    if (model.interactions().totalAvailableSites() == 0) {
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
                    if (model.interactions().totalAvailableSites() == 0) {
                        break;
                    }
                    model.propagateTime();
                    model.singleStep();
                    msd.registerStep(timer.simulationTime(), model.configuration());
                }
                return done;
            },
            py::arg("max_steps"), py::arg("timer"), py::arg("msd"))
        .def("interactions", &LatticeModel::interactions, py::return_value_policy::reference_internal)
        .def("configuration", &LatticeModel::configuration, py::return_value_policy::reference_internal)
        .def("latticeMap", &LatticeModel::latticeMap, py::return_value_policy::reference_internal);
}
