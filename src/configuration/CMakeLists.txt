par_moonolith_add_library(${CMAKE_CURRENT_SOURCE_DIR} ".")

configure_file(${CMAKE_CURRENT_SOURCE_DIR}/moonolith_version.hpp.in
               ${CMAKE_BINARY_DIR}/moonolith_version.hpp)

# configure_file(
# ${CMAKE_CURRENT_SOURCE_DIR}/moonolith_configuration_details.hpp.in
# ${CMAKE_BINARY_DIR}/moonolith_configuration_details.hpp)

install(FILES "${CMAKE_BINARY_DIR}/moonolith_version.hpp" DESTINATION include)

# install(FILES "${CMAKE_BINARY_DIR}/moonolith_configuration_details.hp"
# DESTINATION include)

set_target_properties(
    par_moonolith PROPERTIES VERSION ${MOONOLITH_VERSION}
                             SOVERSION ${MOONOLITH_VERSION_MAJOR})
