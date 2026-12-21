#include "common.h"

#include "mpicommons.h"

void bind_mpicommons(py::module_ &m) {
    auto cls = py::class_<MPICommons>(m, "MPICommons")
                   .def_static("init", &MPICommons::init)
                   .def_static("finalize", &MPICommons::finalize);
#if RUNMPI == true
    // MPI_Comm may be an opaque pointer (e.g. OpenMPI), so avoid casting
    // MPI_COMM_WORLD to int when MPI is enabled.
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
}
