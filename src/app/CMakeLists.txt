function(add_fortran_executable_from_dirs TARGET_NAME)
    # Usage:
    #   add_fortran_executable_from_dirs(name SRCDIRS dir1 dir2 ... LIBS lib1 lib2 ... [EXCLUDE file1 file2 ...])
    set(options)
    set(oneValueArgs)
    set(multiValueArgs SRCDIRS LIBS EXCLUDE)
    cmake_parse_arguments(AFE "${options}" "${oneValueArgs}" "${multiValueArgs}" ${ARGN})

    if(NOT AFE_SRCDIRS)
        message(FATAL_ERROR "add_fortran_executable_from_dirs: no SRCDIRS specified")
    endif()

    # Collect sources from all provided directories
    set(ALL_SRC_FILES "")
    foreach(DIR ${AFE_SRCDIRS})
        file(GLOB DIR_SOURCES CONFIGURE_DEPENDS "${DIR}/*.f90")
        list(APPEND ALL_SRC_FILES ${DIR_SOURCES})
        # A few helpers have to be C: the cycle counter calls perf_event_open,
        # which has no Fortran binding.
        file(GLOB DIR_C_SOURCES CONFIGURE_DEPENDS "${DIR}/*.c")
        list(APPEND ALL_SRC_FILES ${DIR_C_SOURCES})
    endforeach()

    # Leave out the files named in EXCLUDE (file names, matched at the end of the path)
    foreach(NAME ${AFE_EXCLUDE})
        list(FILTER ALL_SRC_FILES EXCLUDE REGEX "/${NAME}$")
    endforeach()

    if(NOT ALL_SRC_FILES)
        message(FATAL_ERROR "No Fortran source files found in directories: ${AFE_SRCDIRS}")
    endif()

    # Create the executable
    add_executable(${TARGET_NAME} ${ALL_SRC_FILES})

    # All sources here are Fortran, but TecIO is a C++ archive: without this
    # CMake infers CXX for the link step and the Fortran main is never seen
    # ("undefined reference to `main'").
    set_target_properties(${TARGET_NAME} PROPERTIES LINKER_LANGUAGE Fortran)

    # Link libraries
    target_link_libraries(${TARGET_NAME} PRIVATE ${AFE_LIBS})

    # Fortran module directory handling
    target_include_directories(${TARGET_NAME} PRIVATE
        $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>
    )

    # Optional: OpenMP support
    if(USE_OPENMP)
        target_link_libraries(${TARGET_NAME} PRIVATE OpenMP::OpenMP_Fortran)
    endif()

    # Optional: TECIO / pthread support
    if(USE_TECIO)
        target_link_libraries(${TARGET_NAME} PRIVATE pthread)
    endif()
endfunction()


# The commit of each repository an executable is built from (NAMES, comma-separated, in order), written again at every
# build into the module hydra_Build_Stamp, which the header of the run prints
function(hydra_build_stamp TARGET_NAME NAMES)
    set(STAMP ${CMAKE_BINARY_DIR}/generated/${TARGET_NAME}_Build_Stamp.f90)
    set(STAMP_CMD ${CMAKE_COMMAND} -DSRC=${CMAKE_SOURCE_DIR} -DOUT=${STAMP} "-DNAMES=${NAMES}"
                  -DDIR_ORION=${orion_SOURCE_DIR} -DDIR_OSLO=${oslo_SOURCE_DIR} -DDIR_FLINT=${flint_SOURCE_DIR}
                  -DDIR_MOSE=${HYDRA_MOSE_DIR} -DDIR_ICE=${HYDRA_ICE_DIR} -DDIR_IGLOO=${HYDRA_IGLOO_DIR}
                  -DDIR_FUSS=${HYDRA_FUSS_DIR} -DDIR_ARES=${HYDRA_ARES_DIR}
                  -P ${CMAKE_SOURCE_DIR}/src/app/common/Build_Stamp.cmake)
    execute_process(COMMAND ${STAMP_CMD})
    add_custom_target(${TARGET_NAME}_stamp COMMAND ${STAMP_CMD} BYPRODUCTS ${STAMP} VERBATIM)
    target_sources(${TARGET_NAME} PRIVATE ${STAMP})
    add_dependencies(${TARGET_NAME} ${TARGET_NAME}_stamp)
endfunction()


# -------------------------------------------------------------------------------------

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/bin)

# hydra-MF
if(EXE_NAME STREQUAL "MF")
    add_fortran_executable_from_dirs(
        hydra_MF
        SRCDIRS
            ${CMAKE_SOURCE_DIR}/src/app/common/base
            ${CMAKE_SOURCE_DIR}/src/app/common/config
            ${CMAKE_SOURCE_DIR}/src/app/MF
        LIBS FUSSL MOSEL FiNeR)
    hydra_build_stamp(hydra_MF "hydra,MOSE,FUSS,ORION,OSLO,FLINT,FiNeR")
ENDIF()

# hydra-AF
if(EXE_NAME STREQUAL "AF")
    add_fortran_executable_from_dirs(
        hydra_AF
        SRCDIRS
            ${CMAKE_SOURCE_DIR}/src/app/common/base
            ${CMAKE_SOURCE_DIR}/src/app/common/config
            ${CMAKE_SOURCE_DIR}/src/app/AF
        LIBS FUSSL ARESL FiNeR)
    hydra_build_stamp(hydra_AF "hydra,ARES,FUSS,ORION,OSLO,FLINT,FiNeR")
ENDIF()

# hydra-MI2
# ORION is listed explicitly: ICEL links it PRIVATE, so type(orion_data) -- which the MI2 coupler
# declares -- does not arrive transitively.
# The shared timers are left out: they use FUSS's MPI module, and only MF and AF call them.
if(EXE_NAME STREQUAL "MI2")
    add_fortran_executable_from_dirs(
        hydra_MI2
        SRCDIRS
            ${CMAKE_SOURCE_DIR}/src/app/common/base
            ${CMAKE_SOURCE_DIR}/src/app/common/config
            ${CMAKE_SOURCE_DIR}/src/app/MI2
        LIBS MOSEL ICEL IGLOOL ORION FiNeR
        EXCLUDE Mod_Timers.f90 hydra_cycles.c)
    # MI2_MPI.f90 calls MPI routines with buffers of several types and ranks: gfortran >= 10 stops on those calls
    # with an mpi module that declares no interfaces for them (MPI 4.1, Section 19.1.3) unless -fallow-argument-mismatch
    # (MOSE and ICE set it on their own Mod_MPI.f90)
    if(USE_MPI AND CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER_EQUAL 10)
        set_source_files_properties(${CMAKE_SOURCE_DIR}/src/app/MI2/MI2_MPI.f90
                                    PROPERTIES COMPILE_OPTIONS -fallow-argument-mismatch)
    endif()

    hydra_build_stamp(hydra_MI2 "hydra,MOSE,ICE,IGLOO,ORION,OSLO,FLINT,FiNeR")
ENDIF()
