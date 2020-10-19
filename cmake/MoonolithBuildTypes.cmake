# MoonolithBuildTypes.cmake

set(CMAKE_CXX_FLAGS_AVX2
    "-Ofast -DNDEBUG  -mavx2 "
    CACHE STRING "Flags for using fast operations and avx2" FORCE)


# set(CMAKE_CXX_STANDARD_REQUIRED ON)
# set(CMAKE_CXX_EXTENSIONS OFF)