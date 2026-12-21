# Build glue for the KMCLib C++ core and its Python extension module.
#
# Layout:
#   third_party/KMCLib/c++/src/*.cpp    pristine upstream sources (never edited)
#   third_party/KMCLib/c++/custom/*.cpp upstream example rate calculators
#   third_party/KMCLib/c++/externals/zip/md5.tar.gz  public-domain MD5
#   cxx/bindings/*.cpp                  pybind11 bindings (this repository)
#
# Upstream's own CMakeLists.txt files are intentionally NOT used: they require
# CMake 2.8 (rejected by CMake >= 4), use the removed cmake_force_cxx_compiler
# module, compile with -Werror and write generated headers into the source
# tree.  Everything below replaces that machinery.

set(KMC_ROOT "${PROJECT_SOURCE_DIR}/third_party/KMCLib/c++")
set(KMC_GEN_DIR "${CMAKE_CURRENT_BINARY_DIR}/gen")

# ---------------------------------------------------------------------------
# Settings shared by every target: the C++ standard and the MSVC switches.
# ---------------------------------------------------------------------------
function(kmc_configure_target target)
  set_target_properties(${target} PROPERTIES
    CXX_STANDARD "${KMC_CXX_STANDARD}"
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
  )
  if(MSVC)
    target_compile_options(${target} PRIVATE /W3 /EHsc /bigobj)
    target_compile_definitions(${target} PRIVATE
      _CRT_SECURE_NO_WARNINGS _USE_MATH_DEFINES NOMINMAX)
  endif()
endfunction()

# ---------------------------------------------------------------------------
# Generated mpiflag.h (upstream generates this into its source tree instead)
# ---------------------------------------------------------------------------
if(KMC_ENABLE_MPI)
  set(KMC_RUNMPI true)
else()
  set(KMC_RUNMPI false)
endif()
file(MAKE_DIRECTORY "${KMC_GEN_DIR}")
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/mpiflag.h.in" "${KMC_GEN_DIR}/mpiflag.h" @ONLY)

# ---------------------------------------------------------------------------
# MD5: extracted from the upstream tarball into the build tree.
#
# hash.cpp includes "externals/md5.h", so the include root must expose an
# externals/ subdirectory; the tarball itself unpacks to md5/{md5.h,md5.c}.
# md5.c is compiled as C++ because upstream links the C++-mangled MD5_*
# symbols (hash.cpp has no extern "C").
# ---------------------------------------------------------------------------
set(MD5_DIR "${CMAKE_CURRENT_BINARY_DIR}/md5")
if(NOT EXISTS "${MD5_DIR}/externals/md5.c")
  file(ARCHIVE_EXTRACT INPUT "${KMC_ROOT}/externals/zip/md5.tar.gz" DESTINATION "${MD5_DIR}")
  file(MAKE_DIRECTORY "${MD5_DIR}/externals")
  file(COPY_FILE "${MD5_DIR}/md5/md5.h" "${MD5_DIR}/externals/md5.h")
  file(COPY_FILE "${MD5_DIR}/md5/md5.c" "${MD5_DIR}/externals/md5.c")
endif()

# ---------------------------------------------------------------------------
# KMCLib core: static library
# ---------------------------------------------------------------------------
file(GLOB KMC_SOURCES CONFIGURE_DEPENDS "${KMC_ROOT}/src/*.cpp")
list(SORT KMC_SOURCES)

# Upstream out-of-bounds read fix (applied in the build tree so third_party/
# remains untouched): both hash.cpp (hashCustomRateInput) and matcher.cpp
# (Matcher::updateSingleRate) evaluate
#   `(*it1).distance <= cutoff && it1 != config_match_list.end()`
# which dereferences `config_match_list.end()` whenever every site in the match
# list lies within `cutoff` (e.g. a 2D hexagonal lattice with cutoff=1.5 where
# range=1 has max distance sqrt(2) < 1.5). Swapping the operands prevents the
# heap buffer over-read / SIGSEGV across Linux, macOS, and Windows.
function(kmc_patch_matchlist_loop filename)
  set(_src "${KMC_ROOT}/src/${filename}")
  set(_dst "${KMC_GEN_DIR}/${filename}")
  file(READ "${_src}" _content)
  set(_bug "while ( (*it1).distance <= cutoff && it1 != config_match_list.end())")
  set(_fix "while ( it1 != config_match_list.end() && (*it1).distance <= cutoff)")
  string(REPLACE "${_bug}" "${_fix}" _patched "${_content}")
  set(_write ON)
  if(EXISTS "${_dst}")
    file(READ "${_dst}" _existing)
    if(_existing STREQUAL _patched)
      set(_write OFF)
    endif()
  endif()
  if(_write)
    file(WRITE "${_dst}" "${_patched}")
  endif()
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_src}")
  list(REMOVE_ITEM KMC_SOURCES "${_src}")
  list(APPEND KMC_SOURCES "${_dst}")
  set(KMC_SOURCES "${KMC_SOURCES}" PARENT_SCOPE)
endfunction()

kmc_patch_matchlist_loop("hash.cpp")
kmc_patch_matchlist_loop("matcher.cpp")

add_library(kmc_core STATIC ${KMC_SOURCES} "${MD5_DIR}/externals/md5.c")
set_source_files_properties("${MD5_DIR}/externals/md5.c" PROPERTIES LANGUAGE CXX)

target_include_directories(kmc_core
  PUBLIC
    "${KMC_ROOT}/src"
  PRIVATE
    "${KMC_GEN_DIR}"
    "${MD5_DIR}"
)

kmc_configure_target(kmc_core)
set_target_properties(kmc_core PROPERTIES
  POSITION_INDEPENDENT_CODE ON          # static lib ends up inside a module
  ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/lib"
)

# The 2016-era sources trip plenty of modern diagnostics; keep them visible but
# non-fatal, and silence the two known-noisy classes.
if(NOT MSVC)
  target_compile_options(kmc_core PRIVATE
    -Wall -Wextra
    -Wno-unused-parameter
    -Wno-deprecated-declarations
  )
endif()

if(KMC_ENABLE_MPI)
  find_package(MPI REQUIRED COMPONENTS CXX)
  target_link_libraries(kmc_core PUBLIC MPI::MPI_CXX)
endif()

# ---------------------------------------------------------------------------
# The upstream example rate calculators (C++ side)
# ---------------------------------------------------------------------------
file(GLOB KMC_CUSTOM_SOURCES CONFIGURE_DEPENDS "${KMC_ROOT}/custom/*.cpp")
list(SORT KMC_CUSTOM_SOURCES)

add_library(kmc_custom STATIC ${KMC_CUSTOM_SOURCES})
target_include_directories(kmc_custom PUBLIC "${KMC_ROOT}/src" "${KMC_ROOT}/custom" PRIVATE "${KMC_GEN_DIR}")
kmc_configure_target(kmc_custom)
set_target_properties(kmc_custom PROPERTIES
  POSITION_INDEPENDENT_CODE ON
  ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/lib"
)

# ---------------------------------------------------------------------------
# pybind11 extension module
#
# The pybind11 CMake package ships inside the PyPI wheel under
# site-packages/pybind11/share/cmake/pybind11, which is not on any default
# CMake search path, so ask pybind11 itself where it lives.
# ---------------------------------------------------------------------------
find_package(Python 3.10 REQUIRED COMPONENTS Interpreter Development.Module)

execute_process(
  COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir
  OUTPUT_VARIABLE _pybind11_cmake_dir
  OUTPUT_STRIP_TRAILING_WHITESPACE
  ERROR_QUIET
)
if(_pybind11_cmake_dir)
  list(APPEND CMAKE_PREFIX_PATH "${_pybind11_cmake_dir}")
endif()
find_package(pybind11 CONFIG REQUIRED)

file(GLOB KMC_BINDING_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/bindings/*.cpp")
list(SORT KMC_BINDING_SOURCES)

pybind11_add_module(_backend MODULE ${KMC_BINDING_SOURCES})
target_link_libraries(_backend PRIVATE kmc_core kmc_custom)
target_include_directories(_backend PRIVATE
  "${KMC_ROOT}/src"
  "${KMC_ROOT}/custom"
  "${KMC_GEN_DIR}"
  "${MD5_DIR}"
)
kmc_configure_target(_backend)
if(MSVC)
  target_compile_options(_backend PRIVATE /utf-8)
endif()

# Published Linux wheels: std::random_device::entropy() needs a libstdc++
# symbol (GLIBCXX_3.4.25) that the manylinux_2_28 policy does not allow, so
# redirect that single reference to compat/random_device_entropy.cpp.
if(KMC_PORTABLE_LINUX_WHEEL)
  if(NOT CMAKE_SYSTEM_NAME STREQUAL "Linux")
    message(FATAL_ERROR "KMC_PORTABLE_LINUX_WHEEL is only meaningful on Linux")
  endif()
  target_sources(_backend PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/compat/random_device_entropy.cpp")
  target_link_options(_backend PRIVATE "LINKER:--wrap=_ZNKSt13random_device13_M_getentropyEv")
endif()

# ---------------------------------------------------------------------------
# Install into the wheel
# ---------------------------------------------------------------------------
install(TARGETS _backend
  LIBRARY DESTINATION "${SKBUILD_PROJECT_NAME}/core/backend"
  RUNTIME DESTINATION "${SKBUILD_PROJECT_NAME}/core/backend"
)

message(STATUS "pykmclib: KMCLib core from ${KMC_ROOT}")
message(STATUS "pykmclib: pybind11 from ${pybind11_INCLUDE_DIRS}")
message(STATUS "pykmclib: MPI ${KMC_ENABLE_MPI}")
message(STATUS "pykmclib: portable Linux wheel ${KMC_PORTABLE_LINUX_WHEEL}")
