# ##############################################################################
# ##############################################################################
# ##############################################################################

add_library(par_moonolith ${LOCAL_SOURCES})
set_compiler_features(par_moonolith)
target_include_directories(
    par_moonolith BEFORE
    PUBLIC $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}>
           $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
           $<INSTALL_INTERFACE:include> $<INSTALL_INTERFACE:include/kernels>)
install(
    TARGETS par_moonolith
    EXPORT ParMoonolithTargets
    RUNTIME DESTINATION bin
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib)

set(MOONOLITH_MODULES
    mesh
    external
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

set(UNIT_TESTS_SOURCES
    "${UNIT_TESTS_SOURCES}"
    PARENT_SCOPE)
set(UNIT_TESTS_HEADERS
    "${UNIT_TESTS_HEADERS}"
    PARENT_SCOPE)
# ##############################################################################
# ##############################################################################
# ##############################################################################

install(FILES par_moonolith.hpp DESTINATION include)

# set(MOONOLITH_LIBRARIES ${MOONOLITH_LIBRARIES} PARENT_SCOPE)

set(MOONOLITH_DEP_INCLUDES
    ${MOONOLITH_DEP_INCLUDES}
    PARENT_SCOPE)
set(MOONOLITH_DEP_LIBRARIES
    ${MOONOLITH_DEP_LIBRARIES}
    PARENT_SCOPE)
