# CMake project file for 'hydra'

cmake_minimum_required(VERSION 3.23)

# ifx (IntelLLVM): the IPO-aware archiver has to be known BEFORE project(). Intel IPO objects hold IR, not machine
# code, so GNU ar/ranlib cannot index them, and from oneAPI 2024 llvm-ar/llvm-ranlib live in <bin>/compiler, where
# CMake's compiler detection does not look (it knows only the 2023 layout, <bin>/../bin-llvm). Detection writes what
# it finds into the build's CMakeFortranCompiler.cmake, and every nested project() (FiNeR, PENF, FACE, ...) reloads
# the archiver from there, so a value set after project() is lost in those subprojects ("CMAKE_Fortran_COMPILER_AR-
# NOTFOUND" in their link rules). Cache entries set here are kept by detection, as -D options would be.
# The compiler is the one CMake will use: -DCMAKE_Fortran_COMPILER, else the FC environment variable (figaro
# --compilers=intel exports FC=ifx). -DIPO_AR=... -DIPO_RANLIB=... give the tools by hand, for any other layout.
if(DEFINED CMAKE_Fortran_COMPILER)
  set(_ipo_fc "${CMAKE_Fortran_COMPILER}")
else()
  set(_ipo_fc "$ENV{FC}")
endif()
get_filename_component(_ipo_fc_name "${_ipo_fc}" NAME)
if(_ipo_fc_name MATCHES "^ifx")
  if(NOT IS_ABSOLUTE "${_ipo_fc}")
    find_program(_ipo_fc_path NAMES "${_ipo_fc}")
    set(_ipo_fc "${_ipo_fc_path}")
  endif()
  get_filename_component(_ipo_bindir "${_ipo_fc}" REALPATH)
  get_filename_component(_ipo_bindir "${_ipo_bindir}" DIRECTORY)
  find_program(IPO_AR     NAMES llvm-ar
               HINTS "${_ipo_bindir}/compiler" "${_ipo_bindir}/../bin-llvm" "${_ipo_bindir}" NO_DEFAULT_PATH)
  find_program(IPO_RANLIB NAMES llvm-ranlib
               HINTS "${_ipo_bindir}/compiler" "${_ipo_bindir}/../bin-llvm" "${_ipo_bindir}" NO_DEFAULT_PATH)
  if(IPO_AR AND IPO_RANLIB)
    set(CMAKE_AR     "${IPO_AR}"     CACHE FILEPATH "Archiver (llvm-ar: IPO objects)")
    set(CMAKE_RANLIB "${IPO_RANLIB}" CACHE FILEPATH "Ranlib (llvm-ranlib: IPO objects)")
    foreach(_ipo_lang Fortran C CXX)
      set(CMAKE_${_ipo_lang}_COMPILER_AR     "${IPO_AR}"     CACHE FILEPATH "IPO-aware archiver (${_ipo_lang})")
      set(CMAKE_${_ipo_lang}_COMPILER_RANLIB "${IPO_RANLIB}" CACHE FILEPATH "IPO-aware ranlib (${_ipo_lang})")
    endforeach()
  endif()
endif()

project (hydra LANGUAGES Fortran CXX C)

set(CMAKE_VERBOSE_MAKEFILE FALSE)
# search path for cmake modules
set(CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake/")

# Set some options the user may choose
# Uncomment the below if you want the user to choose a parallelization library
#OPTION(USE_MPI "Use the MPI library for parallelization" OFF)
OPTION(USE_OPENMP "Use OpenMP for parallelization" ON)

# This INCLUDE statement executes code that sets the compile flags for DEBUG,
# RELEASE, and TESTING. You should  review this file and make sure the flags 
# are to your liking.
INCLUDE(${CMAKE_MODULE_PATH}/SetFortranFlags.cmake)

# ifx 2024.1 compiles the ghost metrics of MOSE and ARES wrongly at -O2 and above without IPO: the check MOSE, ARES and
# FUSS make when built alone, which does not run inside hydra. It only reads the flags of the build type.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM" AND CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER_EQUAL 2024.1
   AND CMAKE_Fortran_COMPILER_VERSION VERSION_LESS 2024.2)
  string(TOUPPER "${CMAKE_BUILD_TYPE}" _ifx_bt)
  separate_arguments(_ifx_flags UNIX_COMMAND "${CMAKE_Fortran_FLAGS} ${CMAKE_Fortran_FLAGS_${_ifx_bt}}")
  set(_ifx_level "no -O option (-O2)")
  set(_ifx_high TRUE)
  set(_ifx_ipo FALSE)
  if(CMAKE_INTERPROCEDURAL_OPTIMIZATION OR CMAKE_INTERPROCEDURAL_OPTIMIZATION_${_ifx_bt})
    set(_ifx_ipo TRUE)
  endif()
  foreach(_ifx_f IN LISTS _ifx_flags)
    if(_ifx_f MATCHES "^[-/]O[01]$")
      set(_ifx_level "${_ifx_f}")
      set(_ifx_high FALSE)
    elseif(_ifx_f MATCHES "^[-/]O([23s]|fast)?$")
      set(_ifx_level "${_ifx_f}")
      set(_ifx_high TRUE)
    elseif(_ifx_f MATCHES "^[-/]Q?ipo$")
      set(_ifx_ipo TRUE)
    endif()
  endforeach()
  if(_ifx_high AND NOT _ifx_ipo)
    # Without IPO this compiler compiles a loop of the ghost metrics of MOSE and ARES wrongly (an error of the
    # compiler: a minimal program in standard Fortran gives wrong values at -O2 and -O3 and the right ones at -O0,
    # -O1 and with -ipo); a solver built so stops at set-up on the check of its ghost metrics or on a negative
    # volume, or runs with wrong ghost metrics. So IPO goes on here; -O0 (--type=DEBUG) and gfortran
    # (--compilers=gnu) remain the IPO-free builds.
    set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)
    message(STATUS "ifx ${CMAKE_Fortran_COMPILER_VERSION} with ${_ifx_level}: IPO turned on (this compiler "
                   "miscompiles the ghost metrics of MOSE and ARES at -O2/-O3 without it)")
  endif()
endif()

# IPO with ifx: the archiver found before project() must have reached the compiler detection; stop here, not on
# the first static library.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
  string(TOUPPER "${CMAKE_BUILD_TYPE}" _ipo_bt)
  if(CMAKE_INTERPROCEDURAL_OPTIMIZATION OR CMAKE_INTERPROCEDURAL_OPTIMIZATION_${_ipo_bt})
    if(NOT CMAKE_Fortran_COMPILER_AR OR NOT CMAKE_Fortran_COMPILER_RANLIB)
      message(FATAL_ERROR "IPO is on but no llvm-ar/llvm-ranlib was found with ${CMAKE_Fortran_COMPILER} "
                          "(looked in <bin>/compiler, <bin>/../bin-llvm and <bin>, <bin> the compiler's directory "
                          "with its links resolved). A static library of IPO objects cannot be indexed by GNU ar. "
                          "Give the tools with -DIPO_AR=... -DIPO_RANLIB=... on a fresh build directory, or build "
                          "without IPO: -O0 (--type=DEBUG) or gfortran (--compilers=gnu).")
    endif()
    message(STATUS "IPO                : enabled (archiver ${CMAKE_Fortran_COMPILER_AR})")
  endif()
endif()
# Locate and set parallelization libraries. There are some CMake peculiarities
# taken care of here, such as the fact that the FindOpenMP routine doesn't know
# about Fortran.
INCLUDE(${CMAKE_MODULE_PATH}/SetParallelizationLibrary.cmake)

# Set directories
include(GNUInstallDirs)
set (CMAKE_Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/modules")

set(MASTER "hydra")

# MORPH, FUSS's mesh-motion component: hydra's submodule, which FUSS adds through MORPH_PATH.
# A cache entry because FUSS declares MORPH_PATH as one, defaulting to its own submodule
# lib/MORPH, which stays empty in hydra's tree: set first, hydra's path is the one FUSS uses.
set ( MORPH_PATH "${CMAKE_CURRENT_SOURCE_DIR}/src/lib/MORPH/" CACHE PATH "MORPH source tree (hydra's submodule src/lib/MORPH)")
# The libraries ORION, OSLO and FLINT and the solvers of this application by release range (cmake/Releases.cmake),
# each checked out in its folder (lib/<NAME>, src/lib/<NAME>, git-ignored) at the newest release in its range, which
# deps.lock (local, git-ignored) then records for the next configures. hydra is the top of its build tree: these requirements select the releases, before any
# solver checks its own. -DSEMVER_UPDATE=ALL selects the newest releases again; -DFETCHCONTENT_SOURCE_DIR_<NAME>=<path>
# builds a checkout as it is. FLINT sets FLINT_SRC, the sources MOSE and ARES compile, in this directory
IF(NOT EXE_NAME MATCHES "^(MF|AF|MI2)$")
    message(FATAL_ERROR "EXE_NAME not set correctly. Choose from: MF, AF, MI2")
ENDIF()
IF(EXE_NAME STREQUAL "MI2" AND USE_MPI)
    # MOSE (Eulerian gas) + ICE (Eulerian condensed) + IGLOO (Lagrangian).
    #
    # MPI is refused at CONFIGURE time, deliberately and permanently -- not deferred work.
    # MOSE decomposes over blocks (is_local_block) while IGLOO requires the FULL gas field
    # replicated identically on every rank (see IGLOO's src/lib/obj_IGLOO.f90 setup_static),
    # so a block-partitioned MOSExIGLOO would silently integrate particles through holes.
    # ICE partitions its own blocks under USE_MPI, but nothing makes its decomposition
    # match MOSE's, and IGLOO's requirement above stands regardless. Refusing to configure
    # beats linking a wrong binary.
    message(FATAL_ERROR
        "hydra-MI2 does not support MPI. MOSE partitions over blocks but IGLOO requires the "
        "full gas field on every rank. "
        "Rebuild without --use-mpi.")
ENDIF()
include(${CMAKE_SOURCE_DIR}/cmake/Releases.cmake)
hydra_releases(OSLO ORION FLINT ${HYDRA_COMPONENTS_${EXE_NAME}})
add_subdirectory(lib/third_party/FiNeR/)
FetchContent_MakeAvailable(OSLO ORION FLINT)
# The solvers, in this order (each reads the ones before); a checkout out of the source tree gets its build folder
foreach(_solver IN LISTS HYDRA_COMPONENTS_${EXE_NAME})
    add_subdirectory(${HYDRA_${_solver}_DIR} ${CMAKE_BINARY_DIR}/src/lib/${_solver})
endforeach()
add_subdirectory(src/app)

# Test suite: ctest --test-dir <build> -L light|medium|heavy (see test/CMakeLists.txt)
enable_testing()
add_subdirectory(test)
