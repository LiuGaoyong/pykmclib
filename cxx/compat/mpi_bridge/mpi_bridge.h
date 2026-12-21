/*
 * Internal C++ control interface for pykmclib's runtime mpi4py bridge.
 */

#ifndef KMC_MPI_BRIDGE_H
#define KMC_MPI_BRIDGE_H

#include <pybind11/pybind11.h>

namespace py = pybind11;

bool kmc_mpi_bridge_is_active();
void kmc_mpi_bridge_set(py::object comm, py::object mpi_int, py::object mpi_double, py::object mpi_sum);
void kmc_mpi_bridge_clear();

#endif  // KMC_MPI_BRIDGE_H
