if(PACKAGE_TESTS)

    set(MOONOLITH_TEST_DIR ${CMAKE_CURRENT_SOURCE_DIR}/src/tests)

    list(APPEND TEST_MODULES .)

    find_project_files(${MOONOLITH_TEST_DIR} "." UNIT_TESTS_HEADERS
                       UNIT_TESTS_SOURCES)

    # ##########################################################################

    enable_testing()
    include(FetchContent)

    FetchContent_Declare(
        googletest
        GIT_REPOSITORY https://github.com/google/googletest.git
        GIT_TAG release-1.10.0)

    FetchContent_GetProperties(googletest)

    if(NOT googletest_POPULATED)
        FetchContent_Populate(googletest)
        add_subdirectory(${googletest_SOURCE_DIR} ${googletest_BINARY_DIR})
    endif()

    include(GoogleTest)

    set_target_properties(gtest PROPERTIES FOLDER extern)
    set_target_properties(gtest_main PROPERTIES FOLDER extern)
    set_target_properties(gmock PROPERTIES FOLDER extern)
    set_target_properties(gmock_main PROPERTIES FOLDER extern)

    message(STATUS "googletest_SOURCE_DIR=${googletest_SOURCE_DIR}")

    macro(moonolith_add_test TESTNAME)
        add_executable(${TESTNAME} ${ARGN})
        add_test(${TESTNAME} ${TESTNAME})

        target_link_libraries(${TESTNAME} gtest gmock par_moonolith)
        gtest_discover_tests(
            ${TESTNAME}
            WORKING_DIRECTORY ${PROJECT_DIR}
            PROPERTIES VS_DEBUGGER_WORKING_DIRECTORY "${PROJECT_DIR}")
        set_target_properties(${TESTNAME} PROPERTIES FOLDER tests)
    endmacro()

    # ##########################################################################

    moonolith_add_test(pm_test ${CMAKE_CURRENT_SOURCE_DIR}/src/test.cpp
                       ${UNIT_TESTS_SOURCES})
endif(PACKAGE_TESTS)
