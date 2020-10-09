file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/TestInstall)

add_custom_target(
    test_install
    COMMAND ${CMAKE_COMMAND} -E remove -f
            ${CMAKE_CURRENT_BINARY_DIR}/TestInstall/CMakeCache.txt
    COMMAND ${CMAKE_COMMAND} -E remove_directory
            ${CMAKE_CURRENT_BINARY_DIR}/TestInstall/CMakeFiles
    COMMAND
        ${CMAKE_COMMAND} -DParMoonolith_DIR=${CMAKE_INSTALL_PREFIX}/lib/cmake/
        ${CMAKE_SOURCE_DIR}/examples/usage_from_external_cmake_project
    COMMAND ${CMAKE_COMMAND} --build . --target all
    COMMAND ${CMAKE_CTEST_COMMAND} -V
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/TestInstall
    COMMENT "Testing the installation"
    VERBATIM)
