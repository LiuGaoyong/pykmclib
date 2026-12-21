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
# MPI backend resolution and generated mpiflag.h
#
#   bridge (default): compile KMCLib with RUNMPI=true against the private
#     cxx/compat/mpi_bridge/mpi.h shim so portable PyPI wheels carry zero
#     libmpi dependency while delegating collectives to mpi4py at runtime.
#   native (-DKMC_ENABLE_MPI=ON): link directly against a system C MPI library
#     (MPI::MPI_C, compatible with MPI 2.0/3.0/3.1/4.0/5.0 and Windows MS-MPI).
#   off: compile KMCLib with RUNMPI=false (serial only).
# ---------------------------------------------------------------------------
if(KMC_ENABLE_MPI)
  set(_kmc_mpi_backend "native")
else()
  string(TOLOWER "${KMC_MPI_BACKEND}" _kmc_mpi_backend)
endif()
if(NOT _kmc_mpi_backend MATCHES "^(bridge|native|off)$")
  message(FATAL_ERROR
    "KMC_MPI_BACKEND must be one of 'bridge', 'native', or 'off' (got '${KMC_MPI_BACKEND}')")
endif()

if(_kmc_mpi_backend STREQUAL "off")
  set(KMC_RUNMPI false)
else()
  set(KMC_RUNMPI true)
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

# Write patched content into ${KMC_GEN_DIR}/${filename} (only when changed so
# incremental builds stay clean) and swap it into KMC_SOURCES without ever
# touching third_party/KMCLib/.
function(kmc_replace_source_in_build_tree filename patched_content)
  set(_src "${KMC_ROOT}/src/${filename}")
  set(_dst "${KMC_GEN_DIR}/${filename}")
  set(_write ON)
  if(EXISTS "${_dst}")
    file(READ "${_dst}" _existing)
    if(_existing STREQUAL "${patched_content}")
      set(_write OFF)
    endif()
  endif()
  if(_write)
    file(WRITE "${_dst}" "${patched_content}")
  endif()
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_src}")
  list(REMOVE_ITEM KMC_SOURCES "${_src}")
  list(APPEND KMC_SOURCES "${_dst}")
  set(KMC_SOURCES "${KMC_SOURCES}" PARENT_SCOPE)
endfunction()

# Upstream MPI routines fix (applied in the build tree whenever RUNMPI=true):
# 1. Guard empty std::vector<int>/<double> in sumOverProcesses() so &send[0]
#    and &data[0] never trigger UB when global_tasks is empty (e.g. all rates
#    cached).
# 2. Short-circuit when MPICommons::size(comm) <= 1 so serial runs avoid
#    redundant heap allocations/copies on every KMC step.
if(NOT _kmc_mpi_backend STREQUAL "off")
  file(READ "${KMC_ROOT}/src/mpiroutines.cpp" _mpir_content)
  string(REPLACE
    "#include \"mpiroutines.h\""
    "#include \"mpiroutines.h\"\n#include \"mpicommons.h\""
    _mpir_content "${_mpir_content}")
  string(REPLACE
    "    // Only one integer is sent."
    "    if (MPICommons::size(comm) <= 1) { return; }\n    // Only one integer is sent."
    _mpir_content "${_mpir_content}")
  string(REPLACE
    "    const int size = 1;\n\n    // Copy the data over to the send buffer."
    "    if (MPICommons::size(comm) <= 1) { return; }\n    const int size = 1;\n\n    // Copy the data over to the send buffer."
    _mpir_content "${_mpir_content}")
  string(REPLACE
    "    const int size = data.size();\n\n    // Copy the data over to the send buffer."
    "    const int size = data.size();\n    if (size == 0 || MPICommons::size(comm) <= 1) { return; }\n\n    // Copy the data over to the send buffer."
    _mpir_content "${_mpir_content}")
  string(FIND "${_mpir_content}" "if (size == 0 || MPICommons::size(comm) <= 1)" _mpir_check)
  if(_mpir_check EQUAL -1)
    message(FATAL_ERROR "Failed to apply build-tree MPI guard patch to mpiroutines.cpp")
  endif()
  kmc_replace_source_in_build_tree("mpiroutines.cpp" "${_mpir_content}")
endif()

# Upstream native MPI lifecycle fix (applied only when linking real MPI::MPI_C):
# - Avoid passing uninitialized `char** argv` to MPI_Init.
# - Check MPI_Initialized / MPI_Finalized so pykmclib coexists safely with
#   mpi4py or host code that already initialized MPI, and never calls
#   MPI_Comm_rank/size/Barrier before init or after finalize.
if(_kmc_mpi_backend STREQUAL "native")
  file(READ "${KMC_ROOT}/src/mpicommons.cpp" _mpic_content)
  string(REPLACE
    "bool inited__    = false;\nbool finalized__ = false;"
    "bool inited__    = false;\nbool finalized__ = false;\nbool we_inited__ = false;"
    _mpic_content "${_mpic_content}")
  string(REPLACE
    "    // Dummy args.\n    int argc = 0;\n    char** argv;\n\n    // Make the init call.\n    MPI_Init( &argc, &argv );"
    "    int already_inited = 0;\n    MPI_Initialized(&already_inited);\n    if (!already_inited) {\n        int argc = 0;\n        char** argv = nullptr;\n        MPI_Init(&argc, &argv);\n        we_inited__ = true;\n    }"
    _mpic_content "${_mpic_content}")
  string(REPLACE
    "        MPI_Finalize();\n        finalized__ = true;"
    "        int already_finalized = 0;\n        MPI_Finalized(&already_finalized);\n        if (we_inited__ && !already_finalized) {\n            MPI_Finalize();\n        }\n        finalized__ = true;"
    _mpic_content "${_mpic_content}")
  string(REPLACE
    "    int rank;\n    MPI_Comm_rank( comm, &rank );\n    return rank;"
    "    int inited = 0, fin = 0;\n    MPI_Initialized(&inited);\n    MPI_Finalized(&fin);\n    if (!inited || fin) { return 0; }\n    int rank = 0;\n    MPI_Comm_rank( comm, &rank );\n    return rank;"
    _mpic_content "${_mpic_content}")
  string(REPLACE
    "    int size;\n    MPI_Comm_size( comm, &size );\n    return size;"
    "    int inited = 0, fin = 0;\n    MPI_Initialized(&inited);\n    MPI_Finalized(&fin);\n    if (!inited || fin) { return 1; }\n    int size = 1;\n    MPI_Comm_size( comm, &size );\n    return size;"
    _mpic_content "${_mpic_content}")
  string(REPLACE
    "    MPI_Barrier( comm );"
    "    int inited = 0, fin = 0;\n    MPI_Initialized(&inited);\n    MPI_Finalized(&fin);\n    if (!inited || fin) { return; }\n    MPI_Barrier( comm );"
    _mpic_content "${_mpic_content}")
  string(FIND "${_mpic_content}" "we_inited__" _mpic_check)
  if(_mpic_check EQUAL -1)
    message(FATAL_ERROR "Failed to apply build-tree MPI lifecycle patch to mpicommons.cpp")
  endif()
  kmc_replace_source_in_build_tree("mpicommons.cpp" "${_mpic_content}")
endif()

add_library(kmc_core STATIC ${KMC_SOURCES} "${MD5_DIR}/externals/md5.c")
set_source_files_properties("${MD5_DIR}/externals/md5.c" PROPERTIES LANGUAGE CXX)

if(_kmc_mpi_backend STREQUAL "bridge")
  target_include_directories(kmc_core
    PUBLIC
      "${CMAKE_CURRENT_SOURCE_DIR}/compat/mpi_bridge"
      "${KMC_ROOT}/src"
    PRIVATE
      "${KMC_GEN_DIR}"
      "${MD5_DIR}"
  )
else()
  target_include_directories(kmc_core
    PUBLIC
      "${KMC_ROOT}/src"
    PRIVATE
      "${KMC_GEN_DIR}"
      "${MD5_DIR}"
  )
endif()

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

if(_kmc_mpi_backend STREQUAL "native")
  find_package(MPI REQUIRED COMPONENTS C)
  target_link_libraries(kmc_core PUBLIC MPI::MPI_C)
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
if(_kmc_mpi_backend STREQUAL "bridge")
  target_sources(_backend PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/compat/mpi_bridge/mpi_bridge.cpp")
  target_include_directories(_backend PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/compat/mpi_bridge")
endif()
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
message(STATUS "pykmclib: MPI backend ${_kmc_mpi_backend} (RUNMPI=${KMC_RUNMPI})")
message(STATUS "pykmclib: portable Linux wheel ${KMC_PORTABLE_LINUX_WHEEL}")
