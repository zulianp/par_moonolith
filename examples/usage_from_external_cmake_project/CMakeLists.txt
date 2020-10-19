cmake_minimum_required(VERSION 3.5)
project(par_moonolith_usage)

include(CMakeFindDependencyMacro)

find_package(ParMoonolith 0 REQUIRED)
# find_package(ParMoonolith 0.1.0 REQUIRED)

# find_package(ParMoonolith REQUIRED)

# we use one of our examples here
add_executable(evt_exe ${CMAKE_SOURCE_DIR}/../example_variational_transfer.cpp)

# import all the dependencies and targets
target_link_libraries(evt_exe ParMoonolith::par_moonolith)

# If you want to test it
enable_testing()
add_test(NAME ParMoonolith.evt_exe COMMAND evt_exe ${CMAKE_SOURCE_DIR}/../data
                                           0)
