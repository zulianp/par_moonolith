list(APPEND TEST_MODULES .)

find_project_files(${CMAKE_CURRENT_SOURCE_DIR} "." UNIT_TESTS_HEADERS
                   UNIT_TESTS_SOURCES)

# foreach(LOCAL_TEST ${LOCAL_TESTS}) list(APPEND UNIT_TESTS_SOURCES
# ${CMAKE_CURRENT_SOURCE_DIR}/${LOCAL_TEST}) endforeach(LOCAL_TEST)

# foreach(LOCAL_TEST ${LOCAL_TEST_HEADERS}) list(APPEND UNIT_TESTS_HEADERS
# ${CMAKE_CURRENT_SOURCE_DIR}/${LOCAL_TEST}) endforeach(LOCAL_TEST)

set(UNIT_TESTS_SOURCES
    ${UNIT_TESTS_SOURCES}
    PARENT_SCOPE)
set(UNIT_TESTS_HEADERS
    ${UNIT_TESTS_HEADERS}
    PARENT_SCOPE)

# ##############################################################################

# include(FetchContent)

# FetchContent_Declare( googletest GIT_REPOSITORY
# https://github.com/google/googletest.git GIT_TAG release-1.8.0)

# FetchContent_GetProperties(googletest) if(NOT googletest_POPULATED)
# FetchContent_Populate(googletest) add_subdirectory(${googletest_SOURCE_DIR}
# ${googletest_BINARY_DIR}) endif()

# ##############################################################################
