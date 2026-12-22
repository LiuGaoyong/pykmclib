#include "common.h"

#include <cmath>
#include <cstring>
#include <unordered_map>

#include <pybind11/numpy.h>

#include "ratecalculator.h"

namespace {

double validate_custom_rate(const double rate, const int process_number) {
    if (!std::isfinite(rate) || rate < 0.0) {
        throw py::value_error("Custom rate calculator returned an invalid rate (" + std::to_string(rate) +
                              ") for process " + std::to_string(process_number) +
                              "; rates must be finite and non-negative.");
    }
    return rate;
}

// Trampoline: lets Python classes override the two C++ callbacks that the
// simulation invokes from inside the KMC loop.
class PyRateCalculator : public RateCalculator {
public:
    using RateCalculator::RateCalculator;

    ~PyRateCalculator() override {
        if (Py_IsInitialized()) {
            py::gil_scoped_acquire gil;
            for (auto &entry : str_cache_) {
                Py_XDECREF(entry.second);
            }
            str_cache_.clear();
            Py_XDECREF(rate_attr_);
            Py_XDECREF(callback_attr_);
            rate_attr_ = nullptr;
            callback_attr_ = nullptr;
        }
    }

    double backendRateCallback(const std::vector<double> geometry, const int len,
                               const std::vector<std::string> &types_before,
                               const std::vector<std::string> &types_after, const double rate_constant,
                               const int process_number, const double global_x, const double global_y,
                               const double global_z) const override {
        py::gil_scoped_acquire gil;

        if (!dispatch_resolved_) {
            resolve_dispatch();
        }
        if (!has_override_) {
            return RateCalculator::backendRateCallback(geometry, len, types_before, types_after, rate_constant,
                                                       process_number, global_x, global_y, global_z);
        }

        // Build the (len, 3) float64 array directly via memcpy instead of
        // boxing every coordinate through a Python list of floats.
        const bool packed_coords = (len >= 0 && geometry.size() == static_cast<size_t>(len) * 3);
        py::object coords_obj;
        if (packed_coords) {
            py::array_t<double> coords({static_cast<py::ssize_t>(len), static_cast<py::ssize_t>(3)});
            if (!geometry.empty()) {
                std::memcpy(coords.mutable_data(), geometry.data(), geometry.size() * sizeof(double));
            }
            coords_obj = std::move(coords);
        } else {
            coords_obj = py::cast(geometry);
        }

        py::tuple before_tuple = build_species_tuple(types_before);
        py::tuple after_tuple = build_species_tuple(types_after);

        // Reserve args_buf[0] before args_buf + 1 as required by CPython's
        // PY_VECTORCALL_ARGUMENTS_OFFSET contract.
        PyObject *ret_ptr = nullptr;
        if (use_direct_rate_ && packed_coords) {
            PyObject *rc_raw = PyFloat_FromDouble(rate_constant);
            PyObject *pn_raw = PyLong_FromLong(process_number);
            if (rc_raw == nullptr || pn_raw == nullptr) {
                Py_XDECREF(rc_raw);
                Py_XDECREF(pn_raw);
                throw py::error_already_set();
            }
            py::object rc_obj = py::reinterpret_steal<py::object>(rc_raw);
            py::object pn_obj = py::reinterpret_steal<py::object>(pn_raw);
            py::object gcoord = build_global_coord(global_x, global_y, global_z);
            PyObject *args_buf[8] = {nullptr,      self_ptr_,        coords_obj.ptr(), before_tuple.ptr(),
                                     after_tuple.ptr(), rc_obj.ptr(), pn_obj.ptr(),     gcoord.ptr()};
            ret_ptr = PyObject_VectorcallMethod(rate_attr_, args_buf + 1, 7 | PY_VECTORCALL_ARGUMENTS_OFFSET, nullptr);
        } else {
            PyObject *len_raw = PyLong_FromLong(len);
            PyObject *rc_raw = PyFloat_FromDouble(rate_constant);
            PyObject *pn_raw = PyLong_FromLong(process_number);
            PyObject *gx_raw = PyFloat_FromDouble(global_x);
            PyObject *gy_raw = PyFloat_FromDouble(global_y);
            PyObject *gz_raw = PyFloat_FromDouble(global_z);
            if (len_raw == nullptr || rc_raw == nullptr || pn_raw == nullptr || gx_raw == nullptr ||
                gy_raw == nullptr || gz_raw == nullptr) {
                Py_XDECREF(len_raw);
                Py_XDECREF(rc_raw);
                Py_XDECREF(pn_raw);
                Py_XDECREF(gx_raw);
                Py_XDECREF(gy_raw);
                Py_XDECREF(gz_raw);
                throw py::error_already_set();
            }
            py::object len_obj = py::reinterpret_steal<py::object>(len_raw);
            py::object rc_obj = py::reinterpret_steal<py::object>(rc_raw);
            py::object pn_obj = py::reinterpret_steal<py::object>(pn_raw);
            py::object gx_obj = py::reinterpret_steal<py::object>(gx_raw);
            py::object gy_obj = py::reinterpret_steal<py::object>(gy_raw);
            py::object gz_obj = py::reinterpret_steal<py::object>(gz_raw);
            PyObject *args_buf[11] = {nullptr,          self_ptr_,       coords_obj.ptr(), len_obj.ptr(),
                                      before_tuple.ptr(), after_tuple.ptr(), rc_obj.ptr(),   pn_obj.ptr(),
                                      gx_obj.ptr(),     gy_obj.ptr(),    gz_obj.ptr()};
            ret_ptr =
                PyObject_VectorcallMethod(callback_attr_, args_buf + 1, 10 | PY_VECTORCALL_ARGUMENTS_OFFSET, nullptr);
        }
        if (ret_ptr == nullptr) {
            throw py::error_already_set();
        }
        py::object ret = py::reinterpret_steal<py::object>(ret_ptr);
        const double rate = PyFloat_AsDouble(ret.ptr());
        if (rate == -1.0 && PyErr_Occurred()) {
            throw py::error_already_set();
        }
        return validate_custom_rate(rate, process_number);
    }

    double backendRateCallbackBuckets(const std::vector<double> geometry, const int len,
                                      const std::vector<TypeBucket> &occupation,
                                      const std::vector<TypeBucket> &update,
                                      const std::vector<std::string> &type_map, const double rate_constant,
                                      const int process_number, const double global_x, const double global_y,
                                      const double global_z) const override {
        py::gil_scoped_acquire gil;
        py::function override =
            py::get_override(static_cast<const RateCalculator *>(this), "backendRateCallbackBuckets");
        if (!override) {
            return RateCalculator::backendRateCallbackBuckets(geometry, len, occupation, update, type_map,
                                                              rate_constant, process_number, global_x, global_y,
                                                              global_z);
        }
        py::object ret = override(geometry, len, occupation, update, type_map, rate_constant, process_number, global_x,
                                  global_y, global_z);
        return validate_custom_rate(ret.cast<double>(), process_number);
    }

private:
    void resolve_dispatch() const {
        py::function override = py::get_override(static_cast<const RateCalculator *>(this), "backendRateCallback");
        if (!override) {
            has_override_ = false;
            dispatch_resolved_ = true;
            return;
        }
        has_override_ = true;
        callback_attr_ = PyUnicode_InternFromString("backendRateCallback");
        rate_attr_ = PyUnicode_InternFromString("rate");
        if (callback_attr_ == nullptr || rate_attr_ == nullptr) {
            Py_XDECREF(callback_attr_);
            Py_XDECREF(rate_attr_);
            callback_attr_ = nullptr;
            rate_attr_ = nullptr;
            throw py::error_already_set();
        }

        // Non-owning pointer: the Python wrapper owns `this` and strictly
        // outlives `PyRateCalculator`, so borrowing avoids any reference cycle.
        py::object self_obj = py::cast(static_cast<const RateCalculator *>(this), py::return_value_policy::reference);
        self_ptr_ = self_obj.ptr();

        // Fast path: if the Python subclass inherits pykmclib's default
        // KMCRateCalculatorPlugin.backendRateCallback unchanged (and the
        // instance has not monkey-patched backendRateCallback in __dict__),
        // invoke self.rate(...) directly from C++ to skip the wrapper frame.
        py::object plugin_mod = py::module_::import("pykmclib.plugins.rate_calculator");
        py::object base_cls = plugin_mod.attr("KMCRateCalculatorPlugin");
        if (py::isinstance(self_obj, base_cls)) {
            py::object cls_cb = py::getattr(py::type::of(self_obj), "backendRateCallback", py::none());
            py::object base_cb = base_cls.attr("backendRateCallback");
            bool instance_override = false;
            py::object inst_dict = py::getattr(self_obj, "__dict__", py::none());
            if (py::isinstance<py::dict>(inst_dict) && inst_dict.contains("backendRateCallback")) {
                instance_override = true;
            }
            if (!instance_override && cls_cb.is(base_cb)) {
                use_direct_rate_ = true;
            }
        }
        dispatch_resolved_ = true;
    }

    static py::object build_global_coord(const double x, const double y, const double z) {
        PyObject *tup = PyTuple_New(3);
        if (tup == nullptr) {
            throw py::error_already_set();
        }
        PyObject *px = PyFloat_FromDouble(x);
        PyObject *py_ = PyFloat_FromDouble(y);
        PyObject *pz = PyFloat_FromDouble(z);
        if (px == nullptr || py_ == nullptr || pz == nullptr) {
            Py_XDECREF(px);
            Py_XDECREF(py_);
            Py_XDECREF(pz);
            Py_DECREF(tup);
            throw py::error_already_set();
        }
        PyTuple_SET_ITEM(tup, 0, px);
        PyTuple_SET_ITEM(tup, 1, py_);
        PyTuple_SET_ITEM(tup, 2, pz);
        return py::reinterpret_steal<py::object>(tup);
    }

    PyObject *intern_species(const std::string &name) const {
        auto it = str_cache_.find(name);
        if (it != str_cache_.end()) {
            return it->second;
        }
        PyObject *str_obj = PyUnicode_FromStringAndSize(name.data(), static_cast<Py_ssize_t>(name.size()));
        if (str_obj == nullptr) {
            throw py::error_already_set();
        }
        str_cache_.emplace(name, str_obj);
        return str_obj;
    }

    py::tuple build_species_tuple(const std::vector<std::string> &names) const {
        PyObject *tup = PyTuple_New(static_cast<Py_ssize_t>(names.size()));
        if (tup == nullptr) {
            throw py::error_already_set();
        }
        for (size_t i = 0; i < names.size(); ++i) {
            PyObject *item = intern_species(names[i]);
            Py_INCREF(item);
            PyTuple_SET_ITEM(tup, static_cast<Py_ssize_t>(i), item);
        }
        return py::reinterpret_steal<py::tuple>(tup);
    }

    mutable bool dispatch_resolved_ = false;
    mutable bool has_override_ = false;
    mutable bool use_direct_rate_ = false;
    mutable PyObject *self_ptr_ = nullptr;
    mutable PyObject *rate_attr_ = nullptr;
    mutable PyObject *callback_attr_ = nullptr;
    mutable std::unordered_map<std::string, PyObject *> str_cache_;
};

class PySimpleDummyBaseClass : public SimpleDummyBaseClass {
public:
    using SimpleDummyBaseClass::SimpleDummyBaseClass;

    std::string whoAmI() const override {
        PYBIND11_OVERRIDE(std::string, SimpleDummyBaseClass, whoAmI);
    }
};

}  // namespace

void bind_ratecalculator(py::module_ &m) {
    py::class_<RateCalculator, PyRateCalculator>(m, "RateCalculator")
        .def(py::init<>())
        .def("backendRateCallback", &RateCalculator::backendRateCallback, py::arg("geometry"), py::arg("len"),
             py::arg("types_before"), py::arg("types_after"), py::arg("rate_constant"), py::arg("process_number"),
             py::arg("global_x"), py::arg("global_y"), py::arg("global_z"))
        .def("backendRateCallbackBuckets", &RateCalculator::backendRateCallbackBuckets, py::arg("geometry"),
             py::arg("len"), py::arg("occupation"), py::arg("update"), py::arg("type_map"),
             py::arg("rate_constant"), py::arg("process_number"), py::arg("global_x"), py::arg("global_y"),
             py::arg("global_z"));

    py::class_<SimpleDummyBaseClass, PySimpleDummyBaseClass>(m, "SimpleDummyBaseClass")
        .def(py::init<>())
        .def("whoAmI", &SimpleDummyBaseClass::whoAmI);

    m.def("callWhoAmI", &callWhoAmI, py::arg("obj"));
    m.def("getRate", &getRate, py::arg("rate_calculator"), py::arg("geometry"), py::arg("types_before"),
          py::arg("types_after"), py::arg("rate_constant"), py::arg("process_number"), py::arg("global_x"),
          py::arg("global_y"), py::arg("global_z"));
}
