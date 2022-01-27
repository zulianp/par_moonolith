cmake_minimum_required(VERSION 3.5...3.19)
cmake_policy(SET CMP0048 NEW)

project(
    par_moonolith
    VERSION 0.1.0
    LANGUAGES "CXX"
    HOMEPAGE_URL "https://bitbucket.org/zulianp/par_moonolith"
    DESCRIPTION
        "ParMoonolith: Library for parallel intersection detection, automatic load-balancing, and variational transfer."
)

# Std CMake imports
include(CMakePackageConfigHelpers)

# Our CMake imports
include(cmake/MoonolithCompilerFeatures.cmake)
include(cmake/MoonolithVersion.cmake)
include(cmake/MoonolithDefaults.cmake)
include(cmake/MoonolithOptions.cmake)
include(cmake/MoonolithBuildTypes.cmake)
include(cmake/MoonolithCMakeFunctions.cmake)
include(cmake/MoonolithDependencies.cmake)

# ##############################################################################
# ##############################################################################
# Library
# ##############################################################################

set(MOONOLITH_MODULES
    api
    mesh
    spatialhashing
    opencl
    intersection
    tree
    mpi
    utils
    core
    visual
    configuration)

foreach(MODULE ${MOONOLITH_MODULES})
    add_subdirectory("${MODULE}")
endforeach(MODULE)

# message(STATUS "MOONOLITH_BUILD_INCLUDES: ${MOONOLITH_BUILD_INCLUDES}")
# message(STATUS "MOONOLITH_HEADERS: ${MOONOLITH_HEADERS}") message(STATUS
# "MOONOLITH_SOURCES: ${MOONOLITH_SOURCES}")

add_library(par_moonolith ${MOONOLITH_SOURCES} ${MOONOLITH_HEADERS})

# ##############################################################################
# include

foreach(include ${MOONOLITH_BUILD_INCLUDES})
    target_include_directories(par_moonolith BEFORE
                               PUBLIC $<BUILD_INTERFACE:${include}>)
endforeach()

target_include_directories(
    par_moonolith BEFORE
    PUBLIC $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}>
           $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
           $<INSTALL_INTERFACE:include> $<INSTALL_INTERFACE:include/kernels>)

target_include_directories(par_moonolith PUBLIC ${MOONOLITH_DEP_INCLUDES})

# target_include_directories(
#     par_moonolith BEFORE
#     PUBLIC $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}>
#            $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
#            $<INSTALL_INTERFACE:include> $<INSTALL_INTERFACE:include/kernels>)

# ##############################################################################
# link

target_link_libraries(par_moonolith PUBLIC ${MOONOLITH_DEP_LIBRARIES})

# ##############################################################################
# properties

set_compiler_features(par_moonolith)
set_target_properties(
    par_moonolith PROPERTIES VERSION ${MOONOLITH_VERSION}
                             SOVERSION ${MOONOLITH_VERSION_MAJOR})

# ##############################################################################
# ##############################################################################
# Executables
add_subdirectory(examples)

if(MOONOLITH_ENABLE_TESTING)
    include(tests/tests.cmake)
endif()

if(MOONOLITH_ENABLE_BENCHMARK)
    include(benchmarks/benchmarks.cmake)
endif()

# ##############################################################################
# ##############################################################################
# ##############################################################################
# Installation
# ##############################################################################

install(
    TARGETS par_moonolith
    EXPORT ParMoonolithTargets
    RUNTIME DESTINATION bin
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib)

configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/configuration/par_moonolith_config.hpp.in
    ${CMAKE_BINARY_DIR}/par_moonolith_config.hpp)

install(FILES ${CMAKE_BINARY_DIR}/par_moonolith_config.hpp DESTINATION include)
install(FILES ${MOONOLITH_HEADERS} DESTINATION include)

install(
    EXPORT ParMoonolithTargets
    FILE ParMoonolithTargets.cmake
    NAMESPACE ParMoonolith::
    DESTINATION lib/cmake)

# ##############################################################################

# generate the config file that is includes the exports
configure_package_config_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/cmake/ParMoonolithConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/ParMoonolithConfig.cmake"
    INSTALL_DESTINATION "lib/cmake")

# generate the version file for the config file
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/ParMoonolithConfigVersion.cmake"
    VERSION "${MOONOLITH_VERSION}"
    COMPATIBILITY AnyNewerVersion)

# install the configuration file
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/ParMoonolithConfig.cmake
              ${CMAKE_CURRENT_BINARY_DIR}/ParMoonolithConfigVersion.cmake
        DESTINATION lib/cmake/)

include(cmake/PostInstall.cmake)

# ##############################################################################
# ##############################################################################
# Extra targets
# ##############################################################################

add_custom_target(moonolith_complete)
add_dependencies(moonolith_complete par_moonolith moonolith_examples)

if(MOONOLITH_ENABLE_BENCHMARK)
    add_dependencies(moonolith_complete moonolith_bench)
endif()

if(MOONOLITH_ENABLE_TESTING)
    add_dependencies(moonolith_complete moonolith_test)
endif()

# ##############################################################################
