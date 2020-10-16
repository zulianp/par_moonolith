if(PACKAGE_TESTS)

    set(MOONOLITH_TEST_DIR ${CMAKE_CURRENT_SOURCE_DIR}/src/tests)

    list(APPEND TEST_MODULES .)

    find_project_files(${MOONOLITH_TEST_DIR} "." UNIT_TESTS_HEADERS
                       UNIT_TESTS_SOURCES)

    # ##########################################################################

    enable_testing()

    find_package(GTest QUIET)

    if(NOT GTest_FOUND)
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

        set_target_properties(gtest PROPERTIES FOLDER extern)
        set_target_properties(gtest_main PROPERTIES FOLDER extern)
        set_target_properties(gmock PROPERTIES FOLDER extern)
        set_target_properties(gmock_main PROPERTIES FOLDER extern)

        set(MOONOLITH_G_TEST_LIBRARIES gtest gmock)
    else()
        set(MOONOLITH_G_TEST_LIBRARIES GTest::GTest)
    endif()

    # include(CTest)
    include(GoogleTest)

    macro(moonolith_add_test TESTNAME TEST_FILE TEST_SOURCES)
        add_executable(${TESTNAME} ${TEST_FILE} ${ARGN})
        target_link_libraries(${TESTNAME} par_moonolith
                              ${MOONOLITH_G_TEST_LIBRARIES})
        # add_test(${TESTNAME} ${TESTNAME})
        gtest_add_tests(TARGET ${TESTNAME} SOURCES ${TEST_SOURCES})

        # target_link_libraries(${TESTNAME} gtest gmock par_moonolith)

        # Does not work on cluster env

        # gtest_discover_tests( ${TESTNAME} WORKING_DIRECTORY ${PROJECT_DIR}
        # PROPERTIES VS_DEBUGGER_WORKING_DIRECTORY "${PROJECT_DIR}")

        set_target_properties(${TESTNAME} PROPERTIES FOLDER tests)
    endmacro()

    # ##########################################################################

    moonolith_add_test(pm_test ${CMAKE_CURRENT_SOURCE_DIR}/src/test.cpp
                       ${UNIT_TESTS_SOURCES})
endif(PACKAGE_TESTS)
