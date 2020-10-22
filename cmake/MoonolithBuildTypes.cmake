# MoonolithBuildTypes.cmake

include(cmake/MoonolithSanitizer.cmake)

set(CMAKE_CXX_FLAGS_AVX2
    "-Ofast -DNDEBUG  -mavx2 "
    CACHE STRING "Flags for using fast operations and avx2" FORCE)

# if (CMAKE_BUILD_TYPE STREQUAL "Coverage") include(CodeCoverage)
# setup_target_for_coverage(${PROJECT_NAME}_coverage runUnitTests coverage)

# SET(CMAKE_CXX_FLAGS "-g -O0 -fprofile-arcs -ftest-coverage") SET(CMAKE_C_FLAGS
# "-g -O0 -fprofile-arcs -ftest-coverage") endif() #CMAKE_BUILD_TYPE STREQUAL
# "Coverage"

# set(CMAKE_CXX_STANDARD_REQUIRED ON) set(CMAKE_CXX_EXTENSIONS OFF)
