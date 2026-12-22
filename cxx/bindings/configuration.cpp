#include "common.h"

#include <cstdint>

#include <pybind11/numpy.h>

namespace {

void validate_possible_types(const std::map<std::string, int> &possible_types) {
    for (const auto &entry : possible_types) {
        if (entry.second < 0) {
            throw py::value_error("possible_types values must be non-negative integers");
        }
    }
}

void validate_element_in_possible_types(const std::string &element, const std::map<std::string, int> &possible_types) {
    if (possible_types.find(element) == possible_types.end()) {
        throw py::value_error("species '" + element + "' is not present in possible_types");
    }
}

}  // namespace

void bind_configuration(py::module_ &m) {
    py::class_<Configuration>(m, "Configuration")
        .def(py::init([](const py::array_t<double, py::array::c_style> &coordinates,
                         const std::vector<std::string> &elements,
                         const std::map<std::string, int> &possible_types) {
                 if (coordinates.ndim() != 2 || coordinates.shape(1) != 3) {
                     throw py::value_error("coordinates must be a C-contiguous float64 array of shape (N, 3)");
                 }
                 const auto n = static_cast<size_t>(coordinates.shape(0));
                 if (elements.size() != n) {
                     throw py::value_error("elements length must match coordinates.shape[0]");
                 }
                 validate_possible_types(possible_types);
                 auto buf = coordinates.unchecked<2>();
                 std::vector<std::vector<double>> coords_vec;
                 coords_vec.reserve(n);
                 std::vector<std::vector<std::string>> elems_vec;
                 elems_vec.reserve(n);
                 for (size_t i = 0; i < n; ++i) {
                     validate_element_in_possible_types(elements[i], possible_types);
                     const auto row = static_cast<py::ssize_t>(i);
                     coords_vec.push_back({buf(row, 0), buf(row, 1), buf(row, 2)});
                     elems_vec.push_back({elements[i]});
                 }
                 return new Configuration(coords_vec, elems_vec, possible_types);
             }),
             py::arg("coordinates").noconvert(), py::arg("elements"), py::arg("possible_types"))
        .def(py::init([](const std::vector<std::vector<double>> &coordinates,
                         const std::vector<std::vector<std::string>> &elements,
                         const std::map<std::string, int> &possible_types) {
                 if (coordinates.size() != elements.size()) {
                     throw py::value_error("coordinates and elements must have the same length");
                 }
                 validate_possible_types(possible_types);
                 for (size_t i = 0; i < coordinates.size(); ++i) {
                     if (coordinates[i].size() != 3) {
                         throw py::value_error("each coordinate entry must have exactly 3 values");
                     }
                     if (elements[i].empty()) {
                         throw py::value_error(
                             "each site must contain at least one species entry (use an explicit empty-site species such as 'V')");
                     }
                     for (const auto &species : elements[i]) {
                         validate_element_in_possible_types(species, possible_types);
                     }
                 }
                 return new Configuration(coordinates, elements, possible_types);
             }),
             py::arg("coordinates"), py::arg("elements"), py::arg("possible_types"))
        .def("coordinates", &Configuration::coordinates)
        .def("atomIDCoordinates", &Configuration::atomIDCoordinates)
        .def("atomIdCoordinates", &Configuration::atomIdCoordinates)
        .def("elements", &Configuration::elements)
        .def(
            "siteTypes",
            [](const Configuration &c, const bool flat) {
                const auto &elems = c.elements();
                py::list result(elems.size());
                if (flat) {
                    for (size_t i = 0; i < elems.size(); ++i) {
                        const auto &site = elems[i];
                        if (site.size() == 1) {
                            result[i] = py::str(site[0]);
                        } else {
                            py::list inner(site.size());
                            for (size_t j = 0; j < site.size(); ++j) {
                                inner[j] = py::str(site[j]);
                            }
                            result[i] = std::move(inner);
                        }
                    }
                } else {
                    for (size_t i = 0; i < elems.size(); ++i) {
                        const auto &site = elems[i];
                        py::list inner(site.size());
                        for (size_t j = 0; j < site.size(); ++j) {
                            inner[j] = py::str(site[j]);
                        }
                        result[i] = std::move(inner);
                    }
                }
                return result;
            },
            py::arg("flat") = true)
        .def("siteTypeIndices",
             [](const Configuration &c) {
                 const auto &buckets = c.types();
                 const auto n = static_cast<py::ssize_t>(buckets.size());
                 py::array_t<std::int32_t> out(n);
                 auto *ptr = out.mutable_data();
                 for (size_t i = 0; i < buckets.size(); ++i) {
                     const auto &bucket = buckets[i];
                     const int size = bucket.size();
                     std::int32_t found = -1;
                     int total = 0;
                     int nonzero = 0;
                     for (int j = 0; j < size; ++j) {
                         const int count = bucket[j];
                         if (count < 0) {
                             throw py::value_error(
                                 "siteTypeIndices() encountered a negative species count in site bucket");
                         }
                         if (count != 0) {
                             total += count;
                             nonzero += 1;
                             found = static_cast<std::int32_t>(j);
                         }
                     }
                     if (nonzero != 1 || total != 1 || found < 0) {
                         throw py::value_error(
                             "siteTypeIndices() requires single-occupancy configurations (one particle per site)");
                     }
                     ptr[i] = found;
                 }
                 return out;
             })
        .def("atomIDElements", &Configuration::atomIDElements)
        .def("types", &Configuration::types)
        .def("atomID", &Configuration::atomID)
        .def("movedAtomIDs", &Configuration::movedAtomIDs)
        .def("recentMoveVectors", &Configuration::recentMoveVectors)
        .def("particlesPerType", &Configuration::particlesPerType)
        .def("latestEventProcess", &Configuration::latestEventProcess)
        .def("latestEventSite", &Configuration::latestEventSite)
        .def("typeName", &Configuration::typeName, py::arg("type"))
        .def("typeNames", &Configuration::typeNames)
        .def("setUpdateInfo", &Configuration::setUpdateInfo, py::arg("update_info"))
        .def("updateInfo", &Configuration::updateInfo)
        .def("possibleTypes", &Configuration::possibleTypes)
        .def("__repr__", [](const Configuration &c) {
            return "Configuration(" + std::to_string(c.coordinates().size()) + " sites, " +
                   std::to_string(c.possibleTypes().size()) + " types)";
        });
}
