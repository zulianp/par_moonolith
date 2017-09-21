cmake_minimum_required(VERSION 2.8.8)
project(par_moonolith)

#To kill the policy warning  (maybe not a good idea yet)
set(CMAKE_MACOSX_RPATH 1)
option(ENABLE_SANITIZER "check for memory access problems" OFF)
option(ENABLE_GLIBCXX_DEBUG "uses flags -D_GLIBCXX_DEBUG when compiling in debug mode" OFF)
option(ENABLE_MOONOLITH_PROFILER "Allows to produce profiles of the runs" OFF)

#################################################################################
#################################################################################
#################################################################################

set(MOONOLITH_DEV_FLAGS "-Wall -Wextra -pedantic -Werror ")

if(ENABLE_GLIBCXX_DEBUG)
	set(MOONOLITH_SPECIAL_DEBUG_FLAGS "${MOONOLITH_SPECIAL_DEBUG_FLAGS} -D_GLIBCXX_DEBUG")
endif()

IF(WIN32)
	SET(CMAKE_CXX_FLAGS_DEBUG   "${CMAKE_CXX_FLAGS_DEBUG}   -MP -DWIN32_LEAN_AND_MEAN -DNOMINMAX")
	SET(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -MP -DWIN32_LEAN_AND_MEAN -DNOMINMAX")
ENDIF()

set(MOONOLITH_ROOT_PATH ${CMAKE_CURRENT_SOURCE_DIR}/src)
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${MOONOLITH_ROOT_PATH}/../cmake")

message(STATUS "[Status] MOONOLITH_ROOT_PATH: ${MOONOLITH_ROOT_PATH}")

if( CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR AND NOT MSVC_IDE )
    message(FATAL_ERROR "In-source builds are not allowed.")
endif()

if (ENABLE_SANITIZER AND "${CMAKE_CXX_COMPILER_ID}" STREQUAL "Clang")
	if(${CMAKE_CXX_COMPILER_VERSION} VERSION_GREATER "8.1")
		SET(CMAKE_CXX_FLAGS_DEBUG  "${CMAKE_CXX_FLAGS_DEBUG} -fsanitize=address -fno-omit-frame-pointer -fno-optimize-sibling-calls ")
	endif()
endif()

if(ENABLE_MOONOLITH_PROFILER)
	set(MOONOLITH_PROFILING_ENABLED TRUE)
endif()

#################################################################################
#################################################################################
#################################################################################

find_package(Doxygen)
IF (NOT DOXYGEN_FOUND)
	message(WARNING "Doxygen is needed to build the documentation. Please install it correctly")
ENDIF()

configure_file(${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile.txt  ${CMAKE_BINARY_DIR}  @ONLY IMMEDIATE)
add_custom_target(docs COMMAND ${DOXYGEN_EXECUTABLE} ${CMAKE_BINARY_DIR}/Doxyfile.txt SOURCES ${CMAKE_BINARY_DIR}/Doxyfile.txt)


find_package(MPI REQUIRED)

set(CMAKE_CXX_COMPILER ${MPI_CXX_COMPILER})
set(CMAKE_CXX_COMPILER_DEBUG ${MPI_CXX_COMPILER})

add_subdirectory("src")

#################################################################################
#################################################################################
#################################################################################

add_definitions(${MOONOLITH_DEFS})
include_directories(${MOONOLITH_INCLUDES})
include_directories(${CMAKE_BINARY_DIR})
include_directories(.)


#################################################################################
#################################################################################
#################################################################################

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++11 ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")

configure_file(${MOONOLITH_ROOT_PATH}/par_moonolith_config.hpp.in ${CMAKE_BINARY_DIR}/par_moonolith_config.hpp)

add_executable(par_moonolith_exec ${MOONOLITH_ROOT_PATH}/main.cpp)
target_link_libraries(par_moonolith_exec par_moonolith)

install(TARGETS par_moonolith_exec 
	RUNTIME DESTINATION bin 
	LIBRARY DESTINATION lib 
	ARCHIVE DESTINATION lib 
	)

install(FILES ${CMAKE_BINARY_DIR}/par_moonolith_config.hpp DESTINATION include)

#################################################################################
#################################################################################
#################################################################################

add_executable(pm_test EXCLUDE_FROM_ALL ${MOONOLITH_ROOT_PATH}/test.cpp ${UNIT_TESTS_SOURCES})
target_link_libraries(pm_test par_moonolith)
target_include_directories(pm_test PRIVATE ${MOONOLITH_ROOT_PATH}/tests)

