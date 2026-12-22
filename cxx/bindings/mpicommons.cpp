#include "common.h"

#include "mpicommons.h"
#include "mpiroutines.h"

#ifdef KMC_MPI_BRIDGE
#include "mpi_bridge.h"
#endif

void bind_mpicommons(py::module_ &m) {
    auto cls = py::class_<MPICommons>(m, "MPICommons")
                   .def_static("init", &MPICommons::init)
                   .def_static("finalize", &MPICommons::finalize);
#if RUNMPI == true && !defined(KMC_MPI_BRIDGE)
    // Native MPI: MPI_Comm may be an opaque pointer (e.g. Open MPI), so avoid
    // exposing a raw integer default argument.
    cls.def_static("myRank", []() { return MPICommons::myRank(); })
        .def_static("size", []() { return MPICommons::size(); })
        .def_static("barrier", []() { MPICommons::barrier(); })
        .def_static("isMaster", []() { return MPICommons::isMaster(); });
#else
    cls.def_static("myRank", &MPICommons::myRank, py::arg("comm") = static_cast<int>(MPI_COMM_WORLD))
        .def_static("size", &MPICommons::size, py::arg("comm") = static_cast<int>(MPI_COMM_WORLD))
        .def_static("barrier", &MPICommons::barrier, py::arg("comm") = static_cast<int>(MPI_COMM_WORLD))
        .def_static("isMaster", &MPICommons::isMaster, py::arg("comm") = static_cast<int>(MPI_COMM_WORLD));
#endif

    // Uniform low-level MPI hooks exposed across all build configurations
    // (bridge, native, off) so generated type stubs remain stable.
    m.def(
        "_bcast_int",
        [](int value) {
            distributeToAll(value);
            return value;
        },
        py::arg("value"));
#ifdef KMC_MPI_BRIDGE
    m.def("_mpi_backend_kind", []() { return std::string("bridge"); });
    m.def("_mpi_bridge_active", &kmc_mpi_bridge_is_active);
    m.def("_set_mpi_bridge", &kmc_mpi_bridge_set, py::arg("comm"), py::arg("mpi_int") = py::none(),
          py::arg("mpi_double") = py::none(), py::arg("mpi_sum") = py::none());
    m.def("_clear_mpi_bridge", &kmc_mpi_bridge_clear);
#elif RUNMPI == true
    m.def("_mpi_backend_kind", []() { return std::string("native"); });
    m.def("_mpi_bridge_active", []() { return MPICommons::size() > 1; });
    m.def(
        "_set_mpi_bridge",
        [](py::object /*comm*/, py::object /*mpi_int*/, py::object /*mpi_double*/, py::object /*mpi_sum*/) {
            throw py::value_error(
                "pykmclib was built with native C MPI (KMC_MPI_BACKEND=native); runtime communicator replacement is "
                "not supported.");
        },
        py::arg("comm"), py::arg("mpi_int") = py::none(), py::arg("mpi_double") = py::none(),
        py::arg("mpi_sum") = py::none());
    m.def("_clear_mpi_bridge", []() {});
#else
    m.def("_mpi_backend_kind", []() { return std::string("off"); });
    m.def("_mpi_bridge_active", []() { return false; });
    m.def(
        "_set_mpi_bridge",
        [](py::object /*comm*/, py::object /*mpi_int*/, py::object /*mpi_double*/, py::object /*mpi_sum*/) {
            throw py::value_error(
                "pykmclib was built without MPI support (KMC_MPI_BACKEND=off); rebuild with bridge or native MPI.");
        },
        py::arg("comm"), py::arg("mpi_int") = py::none(), py::arg("mpi_double") = py::none(),
        py::arg("mpi_sum") = py::none());
    m.def("_clear_mpi_bridge", []() {});
#endif
}
