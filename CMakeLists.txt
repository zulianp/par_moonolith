cmake_minimum_required(VERSION 3.5)
project(par_moonolith)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING
      "Choose the type of build, options are: Debug Release
RelWithDebInfo MinSizeRel."
      FORCE)

  	message(STATUS "[Status] CMAKE_BUILD_TYPE=Release")
endif(NOT CMAKE_BUILD_TYPE)

#To kill the policy warning  (maybe not a good idea yet)
set(CMAKE_MACOSX_RPATH 1)
option(ENABLE_SANITIZER "check for memory access problems" OFF)
option(ENABLE_GLIBCXX_DEBUG "uses flags -D_GLIBCXX_DEBUG when compiling in debug mode" OFF)
option(ENABLE_MOONOLITH_PROFILER "Allows producing profiles of the runs" OFF)
option(ENABLE_DEV_MODE "Add additional flags for more strict compilation" OFF)

#################################################################################
#################################################################################
#################################################################################

if(UNIX AND NOT APPLE)
       set(LINUX TRUE)
endif()

if(LINUX)
	set(CMAKE_POSITION_INDEPENDENT_CODE ON)
endif()

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(MoonolithCompilerFeatures)

if(ENABLE_DEV_MODE)
	set(MOONOLITH_DEV_FLAGS "-Wall -Wextra -pedantic -Werror ")
endif()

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


function(find_project_files rootPath dirPaths headers sources)
	SET(verbose TRUE)

	SET(theaders ${${headers}})
	SET(tsources ${${sources}})

	SET(ROOT_PATH ${${rootPath}})
	SET(DIR_PATHS ${${dirPaths}})

	FOREACH(INCLUDE_PATH ${DIR_PATHS})
		INCLUDE_DIRECTORIES(${ROOT_PATH}/${INCLUDE_PATH})

		file(GLOB TEMP_HPPSRC "${ROOT_PATH}/${INCLUDE_PATH}/*.cpp" )
		file(GLOB TEMP_SRC "${ROOT_PATH}/${INCLUDE_PATH}/*.c" )
		file(GLOB TEMP_HPPDR "${ROOT_PATH}/${INCLUDE_PATH}/*.hpp" )
		file(GLOB TEMP_HDR "${ROOT_PATH}/${INCLUDE_PATH}/*.h" )

		SOURCE_GROUP(${INCLUDE_PATH} FILES ${TEMP_HPPDR}; ${TEMP_HDR}; ${TEMP_HPPSRC}; ${TEMP_SRC}; ${TEMP_UI})

		SET(tsources ${tsources}; ${TEMP_SRC}; ${TEMP_HPPSRC})
		SET(theaders ${theaders}; ${TEMP_HDR}; ${TEMP_HPPDR})
	ENDFOREACH(INCLUDE_PATH)

	SET(${headers} ${theaders} PARENT_SCOPE)
	SET(${sources} ${tsources} PARENT_SCOPE)
endfunction()

#################################################################################
#################################################################################
#################################################################################

find_package(Doxygen)
IF (NOT DOXYGEN_FOUND)
	message(WARNING "Doxygen is needed to build the documentation. Please install it correctly")
ENDIF()

configure_file(${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile.txt  ${CMAKE_BINARY_DIR}  @ONLY IMMEDIATE)
add_custom_target(docs COMMAND ${DOXYGEN_EXECUTABLE} ${CMAKE_BINARY_DIR}/Doxyfile.txt SOURCES ${CMAKE_BINARY_DIR}/Doxyfile.txt)


find_package(MPIExtended REQUIRED)


set(CMAKE_CXX_COMPILER ${MPI_CXX_COMPILER})
set(CMAKE_CXX_COMPILER_DEBUG ${MPI_CXX_COMPILER})


find_package(LAPACK)
if(LAPACK_FOUND)
	set(MOONOLITH_HAVE_LAPACK ON)
	set(MOONOLITH_LIBRARIES "${MOONOLITH_LIBRARIES};${LAPACK_LIBRARIES}")
	# message(STATUS "LAPACK: ${LAPACK_LIBRARIES}")
endif()

add_subdirectory(src)
add_subdirectory(examples)

#################################################################################
#################################################################################
#################################################################################

add_definitions(${MOONOLITH_DEFS})
include_directories(${MOONOLITH_INCLUDES})
include_directories(${CMAKE_BINARY_DIR})
include_directories(.)
include_directories(${CMAKE_SOURCE_DIR}/src/opencl/kernels)


#################################################################################
#################################################################################
#################################################################################

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}  ${MOONOLITH_DEV_FLAGS}")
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




add_custom_target(complete)
add_dependencies(complete par_moonolith pm_test pm_examples)


#--------------------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------------------

function(append_list_to_string_for_makefile OUTPUT_STRING PRE_LIST POST_LIST ITEM_PREFIX LIST_OF_STRINGS)
	#http://stackoverflow.com/questions/5248749/passing-a-list-to-a-cmake-macro

	LIST(REMOVE_DUPLICATES LIST_OF_STRINGS)

	SET(TEMPSTR ${${OUTPUT_STRING}} ${PRE_LIST})

	FOREACH(LIST_EL ${LIST_OF_STRINGS})

		string(REGEX MATCH "(.*)framework" IS_FRAME_WORK "${LIST_EL}")
		if(IS_FRAME_WORK)
			get_filename_component(FRAMEWORK_NAME "${LIST_EL}" NAME)
			string(REGEX REPLACE "/${FRAMEWORK_NAME}" "" FRAMEWORK_PATH "${LIST_EL}")
			string(REGEX REPLACE ".framework" "" FRAMEWORK_NAME "${FRAMEWORK_NAME}")

			SET(TEMPSTR "${TEMPSTR}-F${FRAMEWORK_PATH} -framework ${FRAMEWORK_NAME} ")
		else()
	    	SET(TEMPSTR "${TEMPSTR}${ITEM_PREFIX}${LIST_EL} ")
	    endif()
	ENDFOREACH(LIST_EL)

	SET(TEMPSTR "${TEMPSTR} ${POST_LIST}")
	SET(${OUTPUT_STRING} ${TEMPSTR} PARENT_SCOPE)
endfunction()

function(append_list_to_string_for_makefile_with_postfix OUTPUT_STRING PRE_LIST POST_LIST ITEM_PREFIX ITEM_POSTFIX LIST_OF_STRINGS)
	#http://stackoverflow.com/questions/5248749/passing-a-list-to-a-cmake-macro

	LIST(REMOVE_DUPLICATES LIST_OF_STRINGS)

	SET(TEMPSTR ${${OUTPUT_STRING}} ${PRE_LIST})

	FOREACH(LIST_EL ${LIST_OF_STRINGS})

		string(REGEX MATCH "(.*)framework" IS_FRAME_WORK "${LIST_EL}")
		if(IS_FRAME_WORK)
			get_filename_component(FRAMEWORK_NAME "${LIST_EL}" NAME)
			string(REGEX REPLACE "/${FRAMEWORK_NAME}" "" FRAMEWORK_PATH "${LIST_EL}")
			string(REGEX REPLACE ".framework" "" FRAMEWORK_NAME "${FRAMEWORK_NAME}")

			SET(TEMPSTR "${TEMPSTR}-F${FRAMEWORK_PATH} -framework ${FRAMEWORK_NAME} ")
		else()
	    	SET(TEMPSTR "${TEMPSTR}${ITEM_PREFIX}${LIST_EL}${ITEM_POSTFIX} ")
	    endif()
	ENDFOREACH(LIST_EL)

	SET(TEMPSTR "${TEMPSTR} ${POST_LIST}")
	SET(${OUTPUT_STRING} ${TEMPSTR} PARENT_SCOPE)
endfunction()

#################################################################################

function(append_list_to_string_for_cmake OUTPUT_STRING PRE_LIST POST_LIST LIST_OF_STRINGS)
#http://stackoverflow.com/questions/5248749/passing-a-list-to-a-cmake-macro
	LIST(REMOVE_DUPLICATES LIST_OF_STRINGS)

	SET(TEMPSTR ${${OUTPUT_STRING}} ${PRE_LIST})

	FOREACH(LIST_EL ${LIST_OF_STRINGS})
	    SET(TEMPSTR "${TEMPSTR}\t\"${LIST_EL}\"\n")
	ENDFOREACH(LIST_EL)

	SET(TEMPSTR "${TEMPSTR} ${POST_LIST}")
	SET(${OUTPUT_STRING} ${TEMPSTR} PARENT_SCOPE)
endfunction()



# Generate files useful for dependent build systems
set(CONFIG_CONTENT "#Automatically generated by par_moonolith CMakeLists.txt\n\n")

##############################################################################

append_list_to_string_for_makefile(CONFIG_CONTENT "MOONOLITH_INCLUDES=-I${CMAKE_INSTALL_PREFIX}/include -I${CMAKE_INSTALL_PREFIX}/include/kernels " " " "-I" "${MOONOLITH_INCLUDES}")
append_list_to_string_for_makefile(CONFIG_CONTENT "" "\n" "-I" "${MOONOLITH_DEP_INCLUDES}")

append_list_to_string_for_makefile(CONFIG_CONTENT "MOONOLITH_LIBRARIES=-L${CMAKE_INSTALL_PREFIX}/lib -lpar_moonolith ${LIBMESH_LIBRARIES} " "\n" "-l" "${MOONOLITH_LIBRARIES}")



set(CONFIG_CONTENT "${CONFIG_CONTENT}\n")
append_list_to_string_for_makefile(CONFIG_CONTENT "MOONOLITH_DEFS=" "\n" "" "${MOONOLITH_DEFS}")

set(CONFIG_CONTENT "${CONFIG_CONTENT}MOONOLITH_CXX_FLAGS=${CMAKE_CXX_FLAGS}\n")
set(CONFIG_CONTENT "${CONFIG_CONTENT}MOONOLITH_CXX_COMPILER=${CMAKE_CXX_COMPILER}\n")
set(CONFIG_CONTENT "${CONFIG_CONTENT}MOONOLITH_C_COMPILER=${CMAKE_C_COMPILER}\n")

file(WRITE ${CMAKE_BINARY_DIR}/moonolith_config.makefile ${CONFIG_CONTENT})


##############################################################################

set(MOONOLITH_ALL_INCLUDES "${MOONOLITH_INCLUDES};${MOONOLITH_DEP_INCLUDES}")

set(CONFIG_CONTENT "#Automatically generated by par_moonolith CMakeLists.txt\n\n")
append_list_to_string_for_cmake(CONFIG_CONTENT "LIST(APPEND MOONOLITH_INCLUDES\n\t${CMAKE_INSTALL_PREFIX}/include\n\t${CMAKE_INSTALL_PREFIX}/include/kernels\n" ")\n\n" "${MOONOLITH_ALL_INCLUDES}")
append_list_to_string_for_makefile_with_postfix(CONFIG_CONTENT "LIST(APPEND MOONOLITH_LIBRARIES\n\t-L${CMAKE_INSTALL_PREFIX}/lib" "" "\n\t\"-l" "\"" "${MOONOLITH_LIBRARIES}")
append_list_to_string_for_makefile_with_postfix(CONFIG_CONTENT "" "\n)\n\n" "\n\t\"" "\"" "${MOONOLITH_DEP_LIBRARIES}")



append_list_to_string_for_cmake(CONFIG_CONTENT "LIST(APPEND MOONOLITH_DEFS\n" 		  ")\n\n" "${MOONOLITH_DEFS}")
append_list_to_string_for_cmake(CONFIG_CONTENT "LIST(APPEND MOONOLITH_CXX_FLAGS\n"    ")\n\n" "${CMAKE_CXX_FLAGS}")
append_list_to_string_for_cmake(CONFIG_CONTENT "LIST(APPEND MOONOLITH_C_COMPILER\n"   ")\n\n" "${CMAKE_C_COMPILER}")
append_list_to_string_for_cmake(CONFIG_CONTENT "LIST(APPEND MOONOLITH_CXX_COMPILER\n" ")\n\n" "${CMAKE_CXX_COMPILER}")


file(WRITE ${CMAKE_BINARY_DIR}/moonolith_config.cmake ${CONFIG_CONTENT})

install(FILES ${CMAKE_BINARY_DIR}/moonolith_config.makefile DESTINATION config)
install(FILES ${CMAKE_BINARY_DIR}/moonolith_config.cmake 	DESTINATION config)

