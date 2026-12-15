# Writes OUT, the Fortran module hydra_Build_Stamp: hydra_built, the commit of each repository a hydra executable is
# built from, after its release tag when it is at one (printed by hydra_Mod_Print's header). Script mode:
#   cmake -DSRC=<hydra root> -DOUT=<file.f90> -DNAMES=hydra,MOSE,... [-DDIR_<NAME>=<dir>...] -P Build_Stamp.cmake
# NAMES: the repositories, comma-separated, in the order printed; DIR_<NAME>: the folder the build used (default: that of
# cmake/Releases.cmake)
find_program(GIT_EXE git)
set(default_hydra ".")
set(default_MOSE "src/lib/MOSE")
set(default_FUSS "src/lib/FUSS")
set(default_ARES "src/lib/ARES")
set(default_ICE "src/lib/ICE")
set(default_IGLOO "src/lib/IGLOO")
set(default_ORION "lib/ORION")
set(default_OSLO "lib/OSLO")
set(default_FLINT "lib/FLINT")
set(default_FiNeR "lib/third_party/FiNeR")
set(repos "")
string(REPLACE "," ";" names "${NAMES}")
foreach(name ${names})
  list(APPEND repos "${name}=${default_${name}}")
endforeach()
set(items "")
foreach(entry ${repos})
  string(REPLACE "=" ";" pair "${entry}")
  list(GET pair 0 name)
  list(GET pair 1 rel)
  set(stamp "unknown")
  set(dir "${SRC}/${rel}")
  if(DIR_${name})
    set(dir "${DIR_${name}}")
  endif()
  if(GIT_EXE AND EXISTS "${dir}/.git")
    execute_process(COMMAND ${GIT_EXE} -C "${dir}" rev-parse --short=7 HEAD
                    OUTPUT_VARIABLE sha RESULT_VARIABLE rc OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(rc EQUAL 0)
      set(stamp "${sha}")
      # a component at a release: its tag first
      if(NOT name STREQUAL "hydra")
        execute_process(COMMAND ${GIT_EXE} -C "${dir}" describe --tags --exact-match HEAD
                        OUTPUT_VARIABLE tag RESULT_VARIABLE rc OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
        if(rc EQUAL 0)
          set(stamp "${tag} ${sha}")
        endif()
      endif()
      # modified tracked files only; a submodule's own state is its own line
      execute_process(COMMAND ${GIT_EXE} --no-optional-locks -C "${dir}" status --porcelain
                              --untracked-files=no --ignore-submodules=all
                      OUTPUT_VARIABLE dirty RESULT_VARIABLE rc OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
      if(rc EQUAL 0 AND NOT dirty STREQUAL "")
        string(APPEND stamp "-dirty")
      endif()
    endif()
  endif()
  list(APPEND items "${name} ${stamp}")
endforeach()
# the items as one Fortran array constructor, each padded to the longest
set(width 1)
foreach(item ${items})
  string(LENGTH "${item}" n)
  if(n GREATER width)
    set(width ${n})
  endif()
endforeach()
set(ctor "")
foreach(item ${items})
  if(ctor)
    string(APPEND ctor ", &\n      ")
  endif()
  string(APPEND ctor "'${item}'")
endforeach()
get_filename_component(dir "${OUT}" DIRECTORY)
file(MAKE_DIRECTORY "${dir}")
file(WRITE "${OUT}.tmp"
  "!> The commit of each repository the executable is built from, and -dirty when tracked files are modified\n"
  "module hydra_Build_Stamp\n  implicit none\n  private\n"
  "  character(len=${width}), parameter, public :: hydra_built(*) = [character(len=${width}) :: &\n      ${ctor}]\n"
  "end module hydra_Build_Stamp\n")
file(COPY_FILE "${OUT}.tmp" "${OUT}" ONLY_IF_DIFFERENT)
file(REMOVE "${OUT}.tmp")
