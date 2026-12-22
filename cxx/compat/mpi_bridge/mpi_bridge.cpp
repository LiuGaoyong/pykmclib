/*
 * Runtime mpi4py bridge backing the private `kmc_mpi_*` shim functions.
 *
 * - Defaults to zero-overhead serial execution (`rank = 0`, `size = 1`, no
 *   Python/GIL calls) until Python registers a communicator via
 *   `kmc_mpi_bridge_set()`.
 * - Stores raw `PyObject *` pointers instead of static `py::object` values so
 *   C++ static destruction after interpreter finalization can never touch the
 *   Python C API.
 * - Uses zero-copy `py::memoryview::from_buffer` wrappers so mpi4py passes the
 *   C++ buffers directly to the active C MPI library (MPI 2.0/3.0/3.1/4.0/5.0)
 *   while releasing the GIL inside mpi4py's collective calls.
 */

#include "mpi_bridge.h"

#include <stdexcept>

#include "mpi.h"

namespace {

struct BridgeState {
    bool active = false;
    int rank = 0;
    int size = 1;
    PyObject *comm = nullptr;
    PyObject *barrier_fn = nullptr;
    PyObject *bcast_fn = nullptr;
    PyObject *allreduce_fn = nullptr;
    PyObject *mpi_int = nullptr;
    PyObject *mpi_double = nullptr;
    PyObject *mpi_sum = nullptr;
};

BridgeState g_state;

void release_objects_holding_gil() {
    Py_XDECREF(g_state.comm);
    Py_XDECREF(g_state.barrier_fn);
    Py_XDECREF(g_state.bcast_fn);
    Py_XDECREF(g_state.allreduce_fn);
    Py_XDECREF(g_state.mpi_int);
    Py_XDECREF(g_state.mpi_double);
    Py_XDECREF(g_state.mpi_sum);
    g_state.comm = nullptr;
    g_state.barrier_fn = nullptr;
    g_state.bcast_fn = nullptr;
    g_state.allreduce_fn = nullptr;
    g_state.mpi_int = nullptr;
    g_state.mpi_double = nullptr;
    g_state.mpi_sum = nullptr;
}

bool has_mpi_dtype(PyObject *obj) {
    return obj != nullptr && obj != Py_None;
}

}  // namespace

bool kmc_mpi_bridge_is_active() {
    return g_state.active;
}

void kmc_mpi_bridge_set(py::object comm, py::object mpi_int, py::object mpi_double, py::object mpi_sum) {
    if (comm.is_none()) {
        kmc_mpi_bridge_clear();
        return;
    }

    const int rank = comm.attr("Get_rank")().cast<int>();
    const int size = comm.attr("Get_size")().cast<int>();
    if (size < 1) {
        throw py::value_error("MPI communicator Get_size() must return a positive integer");
    }
    if (rank < 0 || rank >= size) {
        throw py::value_error("MPI communicator Get_rank() must satisfy 0 <= rank < size");
    }

    // Resolve and cache bound collective methods up front (before clearing
    // prior state) so invalid communicators leave the previous bridge intact
    // and hot-path collectives avoid repeated attribute lookups.
    py::object barrier_fn = comm.attr("Barrier");
    py::object bcast_fn = comm.attr("Bcast");
    py::object allreduce_fn = comm.attr("Allreduce");

    release_objects_holding_gil();
    g_state.comm = comm.inc_ref().ptr();
    g_state.barrier_fn = barrier_fn.inc_ref().ptr();
    g_state.bcast_fn = bcast_fn.inc_ref().ptr();
    g_state.allreduce_fn = allreduce_fn.inc_ref().ptr();
    g_state.mpi_int = mpi_int.is_none() ? nullptr : mpi_int.inc_ref().ptr();
    g_state.mpi_double = mpi_double.is_none() ? nullptr : mpi_double.inc_ref().ptr();
    g_state.mpi_sum = mpi_sum.is_none() ? nullptr : mpi_sum.inc_ref().ptr();
    g_state.rank = rank;
    g_state.size = size;
    g_state.active = true;
}

void kmc_mpi_bridge_clear() {
    g_state.active = false;
    g_state.rank = 0;
    g_state.size = 1;
    if (Py_IsInitialized()) {
        py::gil_scoped_acquire gil;
        release_objects_holding_gil();
    } else {
        g_state.comm = nullptr;
        g_state.barrier_fn = nullptr;
        g_state.bcast_fn = nullptr;
        g_state.allreduce_fn = nullptr;
        g_state.mpi_int = nullptr;
        g_state.mpi_double = nullptr;
        g_state.mpi_sum = nullptr;
    }
}

int kmc_mpi_init(int * /*argc*/, char *** /*argv*/) {
    // Lifecycle is owned by mpi4py / Python controls; never eagerly initialize.
    return 0;
}

int kmc_mpi_finalize() {
    kmc_mpi_bridge_clear();
    return 0;
}

int kmc_mpi_comm_rank(MPI_Comm /*comm*/, int *rank) {
    if (rank != nullptr) {
        *rank = g_state.rank;
    }
    return 0;
}

int kmc_mpi_comm_size(MPI_Comm /*comm*/, int *size) {
    if (size != nullptr) {
        *size = g_state.size;
    }
    return 0;
}

int kmc_mpi_barrier(MPI_Comm /*comm*/) {
    if (!g_state.active || g_state.size <= 1 || g_state.barrier_fn == nullptr || !Py_IsInitialized()) {
        return 0;
    }
    py::gil_scoped_acquire gil;
    py::reinterpret_borrow<py::object>(g_state.barrier_fn)();
    return 0;
}

int kmc_mpi_bcast(void *buffer, int count, MPI_Datatype datatype, int root, MPI_Comm /*comm*/) {
    if (!g_state.active || g_state.size <= 1 || g_state.bcast_fn == nullptr || count <= 0 || !Py_IsInitialized()) {
        return 0;
    }
    if (datatype != MPI_INT) {
        throw std::invalid_argument("kmc_mpi_bcast only supports MPI_INT");
    }

    py::gil_scoped_acquire gil;
    auto bcast_fn = py::reinterpret_borrow<py::object>(g_state.bcast_fn);
    auto buf_mv = py::memoryview::from_buffer(
        static_cast<int *>(buffer),
        {static_cast<py::ssize_t>(count)},
        {static_cast<py::ssize_t>(sizeof(int))},
        /*readonly=*/false);

    if (has_mpi_dtype(g_state.mpi_int)) {
        auto dtype_obj = py::reinterpret_borrow<py::object>(g_state.mpi_int);
        bcast_fn(py::make_tuple(buf_mv, dtype_obj), root);
    } else {
        bcast_fn(buf_mv, root);
    }
    return 0;
}

int kmc_mpi_allreduce(const void *sendbuf, void *recvbuf, int count, MPI_Datatype datatype, MPI_Op op,
                      MPI_Comm /*comm*/) {
    if (!g_state.active || g_state.size <= 1 || g_state.allreduce_fn == nullptr || count <= 0 || !Py_IsInitialized()) {
        return 0;
    }
    if (op != MPI_SUM) {
        throw std::invalid_argument("kmc_mpi_allreduce only supports MPI_SUM");
    }

    py::gil_scoped_acquire gil;
    auto allreduce_fn = py::reinterpret_borrow<py::object>(g_state.allreduce_fn);

    if (datatype == MPI_INT) {
        auto send_mv = py::memoryview::from_buffer(
            static_cast<const int *>(sendbuf),
            {static_cast<py::ssize_t>(count)},
            {static_cast<py::ssize_t>(sizeof(int))});
        auto recv_mv = py::memoryview::from_buffer(
            static_cast<int *>(recvbuf),
            {static_cast<py::ssize_t>(count)},
            {static_cast<py::ssize_t>(sizeof(int))},
            /*readonly=*/false);
        if (has_mpi_dtype(g_state.mpi_int) && has_mpi_dtype(g_state.mpi_sum)) {
            auto dtype_obj = py::reinterpret_borrow<py::object>(g_state.mpi_int);
            auto sum_obj = py::reinterpret_borrow<py::object>(g_state.mpi_sum);
            allreduce_fn(py::make_tuple(send_mv, dtype_obj), py::make_tuple(recv_mv, dtype_obj), sum_obj);
        } else {
            allreduce_fn(send_mv, recv_mv);
        }
        return 0;
    }

    if (datatype == MPI_DOUBLE) {
        auto send_mv = py::memoryview::from_buffer(
            static_cast<const double *>(sendbuf),
            {static_cast<py::ssize_t>(count)},
            {static_cast<py::ssize_t>(sizeof(double))});
        auto recv_mv = py::memoryview::from_buffer(
            static_cast<double *>(recvbuf),
            {static_cast<py::ssize_t>(count)},
            {static_cast<py::ssize_t>(sizeof(double))},
            /*readonly=*/false);
        if (has_mpi_dtype(g_state.mpi_double) && has_mpi_dtype(g_state.mpi_sum)) {
            auto dtype_obj = py::reinterpret_borrow<py::object>(g_state.mpi_double);
            auto sum_obj = py::reinterpret_borrow<py::object>(g_state.mpi_sum);
            allreduce_fn(py::make_tuple(send_mv, dtype_obj), py::make_tuple(recv_mv, dtype_obj), sum_obj);
        } else {
            allreduce_fn(send_mv, recv_mv);
        }
        return 0;
    }

    throw std::invalid_argument("kmc_mpi_allreduce only supports MPI_INT and MPI_DOUBLE");
}
