set(ExternalProjectName grammar)

include(FetchContent)
FetchContent_Declare(
        ${ExternalProjectName}
        GIT_REPOSITORY https://github.com/duscob/grammar.git
        GIT_TAG 52c5c7ac911334b38ee078988253c40daa0bc95a  # compact: Re-Pair pair hash at load 0.50, rebuilt when deletion marks fill it
        FIND_PACKAGE_ARGS
)

set(${ExternalProjectName}_build_tools ON CACHE BOOL "")
set(${ExternalProjectName}_build_tests OFF CACHE BOOL "")
set(${ExternalProjectName}_build_benchmarks ON CACHE BOOL "")
set(${ExternalProjectName}_install OFF CACHE BOOL "")

FetchContent_MakeAvailable(${ExternalProjectName})

FetchContent_GetProperties(${ExternalProjectName})
include_directories(${${ExternalProjectName}_SOURCE_DIR}/include)
