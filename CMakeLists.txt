cmake_minimum_required(VERSION 3.5)
project(par_moonolith)

set(MOONOLITH_VERSION_MAJOR 0)
set(MOONOLITH_VERSION_MINOR 1)
set(MOONOLITH_VERSION_PATCH 0)
set(MOONOLITH_VERSION
    "${MOONOLITH_VERSION_MAJOR}.${MOONOLITH_VERSION_MINOR}.${MOONOLITH_VERSION_PATCH}"
)

# ##############################################################################
# CMake policies
if(CMAKE_VERSION VERSION_GREATER "3.13.0")
    cmake_policy(SET CMP0079 NEW)
endif()

# To kill the policy warning  (maybe not a good idea yet)
set(CMAKE_MACOSX_RPATH 1)
set_property(GLOBAL PROPERTY USE_FOLDERS ON)

# ##############################################################################
option(BUILD_SHARED_LIBS "build shared libraries" OFF)
option(USE_XSDK_DEFAULTS "XSDK mode" OFF)

# option(MOONOLITH_ENABLE_SANITIZER "check for memory access problems" OFF)
option(MOONOLITH_ENABLE_GLIBCXX_DEBUG
       "uses flags -D_GLIBCXX_DEBUG when compiling in debug mode" OFF)
option(MOONOLITH_ENABLE_PROFILER "Allows producing profiles of the runs" OFF)
option(MOONOLITH_ENABLE_DEV_MODE
       "Add additional flags for more strict compilation" OFF)

get_directory_property(HAS_PARENT PARENT_DIRECTORY)
if(HAS_PARENT)
    option(PACKAGE_TESTS "Build the tests" OFF)
    option(MOONOLITH_ENABLE_BENCHMARK "enable benchmark suite" OFF)
else()
    option(PACKAGE_TESTS "Build the tests" ON)
    option(MOONOLITH_ENABLE_BENCHMARK "enable benchmark suite" ON)
endif()

# ##############################################################################
# DEBUGGING AND EXTRA BUILD TYPES
# ##############################################################################
include(cmake/MoonolithSanitizer.cmake)
include(cmake/MoonolithBuildTypes.cmake)

# ##############################################################################
# XSDK_PRECISION
# ##############################################################################

if(NOT XSDK_PRECISION OR USE_XSDK_DEFAULTS)
    set(XSDK_PRECISION "DOUBLE")
endif()

string(COMPARE EQUAL ${XSDK_PRECISION} "DOUBLE" MOONOLITH_HAVE_DOUBLE_PRECISION)
string(COMPARE EQUAL ${XSDK_PRECISION} "SINGLE" MOONOLITH_HAVE_SINGLE_PRECISION)
string(COMPARE EQUAL ${XSDK_PRECISION} "QUAD" MOONOLITH_HAVE_QUAD_PRECISION)

# ##############################################################################
# XSDK_INDEX_SIZE
# ##############################################################################

if(USE_XSDK_DEFAULTS)
    set(XSDK_INDEX_SIZE 32)
    set(MOONOLITH_INDEX_SIZE 32)
else()
    if(XSDK_INDEX_SIZE)
        set(MOONOLITH_INDEX_SIZE ${XSDK_INDEX_SIZE})
    elseif(NOT MOONOLITH_INDEX_SIZE)
        set(XSDK_INDEX_SIZE 64)
        set(MOONOLITH_INDEX_SIZE 64)
    endif()
endif()

# ##############################################################################
# Handle xSDK defaults
# ##############################################################################

include(CMakeDependentOption)
cmake_dependent_option(BUILD_SHARED_LIBS "Build shared libraries" OFF
                       "NOT USE_XSDK_DEFAULTS" ON)

# FIXME: LAPACK supporting long double?
cmake_dependent_option(MOONOLITH_ENABLE_LAPACK "Enable
Lapack for dense matrix operations" ON "NOT MOONOLITH_HAVE_QUAD_PRECISION" OFF)

# MPI is required cmake_dependent_option(MOONOLITH_ENABLE_MPI "Enable MPI
# support" ON "NOT TPL_ENABLE_MPI" OFF)

if(NOT CMAKE_BUILD_TYPE)
    if(USE_XSDK_DEFAULTS)

        set(CMAKE_BUILD_TYPE
            "Debug"
            CACHE STRING "Choose the type of build, options are: Debug Release
        RelWithDebInfo MinSizeRel." FORCE)

        message(
            STATUS
                "[Status] Since USE_XSDK_DEFAULTS=ON then CMAKE_BUILD_TYPE=Debug"
        )

    else()
        set(CMAKE_BUILD_TYPE
            "Release"
            CACHE STRING "Choose the type of build, options are: Debug Release
RelWithDebInfo MinSizeRel." FORCE)

        message(STATUS "[Status] CMAKE_BUILD_TYPE=Release")

    endif()
endif(NOT CMAKE_BUILD_TYPE)

# ##############################################################################
# ##############################################################################
# ##############################################################################

include(cmake/MoonolithVersion.cmake)

if(UNIX AND NOT APPLE)
    set(LINUX TRUE)
endif()

if(LINUX)
    set(CMAKE_POSITION_INDEPENDENT_CODE ON)
endif()

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(MoonolithCompilerFeatures)

if(MOONOLITH_ENABLE_DEV_MODE)
    set(MOONOLITH_DEV_FLAGS
        "-Wall -Wextra -pedantic -Werror -Werror=enum-compare -Werror=delete-non-virtual-dtor -Werror=reorder -Werror=return-type" # -Werror=uninitialized
    )
endif()

if(MOONOLITH_ENABLE_GLIBCXX_DEBUG)
    set(MOONOLITH_SPECIAL_DEBUG_FLAGS
        "${MOONOLITH_SPECIAL_DEBUG_FLAGS} -D_GLIBCXX_DEBUG")
endif()

if(WIN32)
    add_definitions(/bigobj)
    set(CMAKE_CXX_FLAGS_DEBUG
        "${CMAKE_CXX_FLAGS_DEBUG}   -MP -DWIN32_LEAN_AND_MEAN -DNOMINMAX")
    set(CMAKE_CXX_FLAGS_RELEASE
        "${CMAKE_CXX_FLAGS_RELEASE} -MP -DWIN32_LEAN_AND_MEAN -DNOMINMAX")
endif()

set(MOONOLITH_ROOT_PATH ${CMAKE_CURRENT_SOURCE_DIR}/src)
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${MOONOLITH_ROOT_PATH}/../cmake")

# message(STATUS "[Status] MOONOLITH_ROOT_PATH: ${MOONOLITH_ROOT_PATH}")

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR AND NOT MSVC_IDE)
    message(FATAL_ERROR "In-source builds are not allowed.")
endif()

# if(MOONOLITH_ENABLE_SANITIZER AND "${CMAKE_CXX_COMPILER_ID}" STREQUAL "Clang")
# if(${CMAKE_CXX_COMPILER_VERSION} VERSION_GREATER "8.1")
# set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -fsanitize=address
# -fno-omit-frame-pointer -fno-optimize-sibling-calls " ) endif() endif()

if(MOONOLITH_ENABLE_PROFILER)
    set(MOONOLITH_PROFILING_ENABLED TRUE)
endif()

# ##############################################################################
# ##############################################################################
# ##############################################################################

macro(par_moonolith_add_library libraryRootDir subDirs)
    set(LOCAL_HEADERS "")
    set(LOCAL_SOURCES "")
    find_project_files(${libraryRootDir} "${subDirs}" LOCAL_HEADERS
                       LOCAL_SOURCES)

    # if(LOCAL_SOURCES)
    target_sources(par_moonolith PRIVATE ${LOCAL_SOURCES})
    # else() message("LOCAL_SOURCES: ${LOCAL_SOURCES}") endif()

    install(FILES ${LOCAL_HEADERS} DESTINATION include)
    foreach(MODULE ${subDirs})
        target_include_directories(
            par_moonolith BEFORE
            PUBLIC $<BUILD_INTERFACE:${libraryRootDir}/${MODULE}>)
    endforeach(MODULE)
endmacro()

function(find_project_files rootPath dirPaths headers sources)
    set(verbose TRUE)

    set(theaders ${${headers}})
    set(tsources ${${sources}})

    foreach(INCLUDE_PATH ${dirPaths})
        # include_directories(${rootPath}/${INCLUDE_PATH})

        file(GLOB TEMP_HPPSRC CONFIGURE_DEPENDS
             "${rootPath}/${INCLUDE_PATH}/*.cpp")
        file(GLOB TEMP_SRC CONFIGURE_DEPENDS "${rootPath}/${INCLUDE_PATH}/*.c")
        file(GLOB TEMP_HPPDR CONFIGURE_DEPENDS
             "${rootPath}/${INCLUDE_PATH}/*.hpp")
        file(GLOB TEMP_HDR CONFIGURE_DEPENDS "${rootPath}/${INCLUDE_PATH}/*.h")

        source_group(
            ${INCLUDE_PATH} FILES ${TEMP_HPPDR}; ${TEMP_HDR}; ${TEMP_HPPSRC};
                                  ${TEMP_SRC}; ${TEMP_UI})

        set(tsources ${tsources}; ${TEMP_SRC}; ${TEMP_HPPSRC})
        set(theaders ${theaders}; ${TEMP_HDR}; ${TEMP_HPPDR})
    endforeach(INCLUDE_PATH)

    set(${headers}
        ${theaders}
        PARENT_SCOPE)
    set(${sources}
        ${tsources}
        PARENT_SCOPE)
endfunction()

# ##############################################################################
# ##############################################################################
# ##############################################################################

find_package(Doxygen)

if(DOXYGEN_FOUND)
    configure_file(${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile.txt ${CMAKE_BINARY_DIR}
                   @ONLY IMMEDIATE)
    add_custom_target(
        docs
        COMMAND ${DOXYGEN_EXECUTABLE} ${CMAKE_BINARY_DIR}/Doxyfile.txt
        SOURCES ${CMAKE_BINARY_DIR}/Doxyfile.txt)

endif()

# ##############################################################################
find_package(MPIExtended REQUIRED)

if(MPI_FOUND)
    list(APPEND MOONOLITH_DEP_INCLUDES ${MPI_C_INCLUDE_PATH})
    list(APPEND MOONOLITH_DEP_INCLUDES ${MPI_CXX_INCLUDE_PATH})
    list(APPEND MOONOLITH_DEP_LIBRARIES ${MPI_C_LIBRARIES})
    list(APPEND MOONOLITH_DEP_LIBRARIES ${MPI_CXX_LIBRARIES})
    set(MOONOLITH_HAVE_MPI TRUE)
    message(STATUS "Found MPI MPI_C_INCLUDE_PATH=${MPI_C_INCLUDE_PATH}
    MPI_CXX_INCLUDE_PATH=${MPI_CXX_INCLUDE_PATH}
    MPI_C_LIBRARIES=${MPI_C_LIBRARIES}
    MPI_CXX_LIBRARIES=${MPI_CXX_LIBRARIES}")
else()
    message(FATAL_ERROR "We should never end up here, because find_package above is REQUIRED")
endif()

# ##############################################################################

add_subdirectory(src)
add_subdirectory(examples)

# ##############################################################################
# ##############################################################################
# ##############################################################################

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}  ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG
    "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")

configure_file(${MOONOLITH_ROOT_PATH}/par_moonolith_config.hpp.in
               ${CMAKE_BINARY_DIR}/par_moonolith_config.hpp)

add_executable(par_moonolith_exec ${MOONOLITH_ROOT_PATH}/main.cpp)
target_link_libraries(par_moonolith_exec par_moonolith)

install(
    TARGETS par_moonolith_exec
    RUNTIME DESTINATION bin
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib)

install(FILES ${CMAKE_BINARY_DIR}/par_moonolith_config.hpp DESTINATION include)

# ##############################################################################
# ##############################################################################
# ##############################################################################

if(PACKAGE_TESTS)
    include(src/tests/tests.cmake)
endif()

if(MOONOLITH_ENABLE_BENCHMARK)
    include(src/benchmarks/benchmarks.cmake)
endif()
# --------------------------------------------------------------------------------------------------
# --------------------------------------------------------------------------------------------------

function(append_list_to_string_for_makefile OUTPUT_STRING PRE_LIST POST_LIST
         ITEM_PREFIX LIST_OF_STRINGS)
    # http://stackoverflow.com/questions/5248749/passing-a-list-to-a-cmake-macro

    list(REMOVE_DUPLICATES LIST_OF_STRINGS)

    set(TEMPSTR ${${OUTPUT_STRING}} ${PRE_LIST})

    foreach(LIST_EL ${LIST_OF_STRINGS})

        string(REGEX MATCH "(.*)framework" IS_FRAME_WORK "${LIST_EL}")
        if(IS_FRAME_WORK)
            get_filename_component(FRAMEWORK_NAME "${LIST_EL}" NAME)
            string(REGEX REPLACE "/${FRAMEWORK_NAME}" "" FRAMEWORK_PATH
                                 "${LIST_EL}")
            string(REGEX REPLACE ".framework" "" FRAMEWORK_NAME
                                 "${FRAMEWORK_NAME}")

            set(TEMPSTR
                "${TEMPSTR}-F${FRAMEWORK_PATH} -framework ${FRAMEWORK_NAME} ")
        else()
            set(TEMPSTR "${TEMPSTR}${ITEM_PREFIX}${LIST_EL} ")
        endif()
    endforeach(LIST_EL)

    set(TEMPSTR "${TEMPSTR} ${POST_LIST}")
    set(${OUTPUT_STRING}
        ${TEMPSTR}
        PARENT_SCOPE)
endfunction()

function(
    append_list_to_string_for_makefile_with_postfix
    OUTPUT_STRING
    PRE_LIST
    POST_LIST
    ITEM_PREFIX
    ITEM_POSTFIX
    LIST_OF_STRINGS)
    # http://stackoverflow.com/questions/5248749/passing-a-list-to-a-cmake-macro

    list(REMOVE_DUPLICATES LIST_OF_STRINGS)

    set(TEMPSTR ${${OUTPUT_STRING}} ${PRE_LIST})

    foreach(LIST_EL ${LIST_OF_STRINGS})

        string(REGEX MATCH "(.*)framework" IS_FRAME_WORK "${LIST_EL}")
        if(IS_FRAME_WORK)
            get_filename_component(FRAMEWORK_NAME "${LIST_EL}" NAME)
            string(REGEX REPLACE "/${FRAMEWORK_NAME}" "" FRAMEWORK_PATH
                                 "${LIST_EL}")
            string(REGEX REPLACE ".framework" "" FRAMEWORK_NAME
                                 "${FRAMEWORK_NAME}")

            set(TEMPSTR
                "${TEMPSTR}-F${FRAMEWORK_PATH} -framework ${FRAMEWORK_NAME} ")
        else()
            set(TEMPSTR "${TEMPSTR}${ITEM_PREFIX}${LIST_EL}${ITEM_POSTFIX} ")
        endif()
    endforeach(LIST_EL)

    set(TEMPSTR "${TEMPSTR} ${POST_LIST}")
    set(${OUTPUT_STRING}
        ${TEMPSTR}
        PARENT_SCOPE)
endfunction()

# ##############################################################################

function(append_list_to_string_for_cmake OUTPUT_STRING PRE_LIST POST_LIST
         LIST_OF_STRINGS)
    # http://stackoverflow.com/questions/5248749/passing-a-list-to-a-cmake-macro
    list(REMOVE_DUPLICATES LIST_OF_STRINGS)

    set(TEMPSTR ${${OUTPUT_STRING}} ${PRE_LIST})

    foreach(LIST_EL ${LIST_OF_STRINGS})
        set(TEMPSTR "${TEMPSTR}\t\"${LIST_EL}\"\n")
    endforeach(LIST_EL)

    set(TEMPSTR "${TEMPSTR} ${POST_LIST}")
    set(${OUTPUT_STRING}
        ${TEMPSTR}
        PARENT_SCOPE)
endfunction()

# Generate files useful for dependent build systems
set(CONFIG_CONTENT
    "#Automatically generated by par_moonolith CMakeLists.txt\n\n")

# ##############################################################################

append_list_to_string_for_makefile(
    CONFIG_CONTENT
    "MOONOLITH_INCLUDES=-I${CMAKE_INSTALL_PREFIX}/include -I${CMAKE_INSTALL_PREFIX}/include/kernels "
    " "
    "-I"
    "${MOONOLITH_INCLUDES}")
append_list_to_string_for_makefile(CONFIG_CONTENT "" "\n" "-I"
                                   "${MOONOLITH_DEP_INCLUDES}")

append_list_to_string_for_makefile(
    CONFIG_CONTENT
    "MOONOLITH_LIBRARIES=-L${CMAKE_INSTALL_PREFIX}/lib -lpar_moonolith ${LAPACK_LIBRARIES} "
    "\n"
    "-l"
    "${MOONOLITH_LIBRARIES}")

set(CONFIG_CONTENT "${CONFIG_CONTENT}\n")
append_list_to_string_for_makefile(CONFIG_CONTENT "MOONOLITH_DEFS=" "\n" ""
                                   "${MOONOLITH_DEFS}")

set(CONFIG_CONTENT "${CONFIG_CONTENT}MOONOLITH_CXX_FLAGS=${CMAKE_CXX_FLAGS}\n")
set(CONFIG_CONTENT
    "${CONFIG_CONTENT}MOONOLITH_CXX_COMPILER=${CMAKE_CXX_COMPILER}\n")
set(CONFIG_CONTENT
    "${CONFIG_CONTENT}MOONOLITH_C_COMPILER=${CMAKE_C_COMPILER}\n")

file(WRITE ${CMAKE_BINARY_DIR}/moonolith_config.makefile ${CONFIG_CONTENT})

# ##############################################################################

set(MOONOLITH_ALL_INCLUDES "${MOONOLITH_INCLUDES};${MOONOLITH_DEP_INCLUDES}")

set(CONFIG_CONTENT
    "#Automatically generated by par_moonolith CMakeLists.txt\n\n")
append_list_to_string_for_cmake(
    CONFIG_CONTENT
    "LIST(APPEND MOONOLITH_INCLUDES\n\t${CMAKE_INSTALL_PREFIX}/include\n\t${CMAKE_INSTALL_PREFIX}/include/kernels\n"
    ")\n\n"
    "${MOONOLITH_ALL_INCLUDES}")
append_list_to_string_for_makefile_with_postfix(
    CONFIG_CONTENT
    "LIST(APPEND MOONOLITH_LIBRARIES\n\t-L${CMAKE_INSTALL_PREFIX}/lib\n\t-lpar_moonolith"
    ""
    "\n\t\""
    "\""
    "${MOONOLITH_LIBRARIES}")
append_list_to_string_for_makefile_with_postfix(
    CONFIG_CONTENT "" "\n)\n\n" "\n\t\"" "\"" "${MOONOLITH_DEP_LIBRARIES}")

append_list_to_string_for_cmake(CONFIG_CONTENT "LIST(APPEND MOONOLITH_DEFS\n"
                                ")\n\n" "${MOONOLITH_DEFS}")
append_list_to_string_for_cmake(
    CONFIG_CONTENT "LIST(APPEND MOONOLITH_CXX_FLAGS\n" ")\n\n"
    "${CMAKE_CXX_FLAGS}")
append_list_to_string_for_cmake(
    CONFIG_CONTENT "LIST(APPEND MOONOLITH_C_COMPILER\n" ")\n\n"
    "${CMAKE_C_COMPILER}")
append_list_to_string_for_cmake(
    CONFIG_CONTENT "LIST(APPEND MOONOLITH_CXX_COMPILER\n" ")\n\n"
    "${CMAKE_CXX_COMPILER}")

file(WRITE ${CMAKE_BINARY_DIR}/moonolith_config.cmake ${CONFIG_CONTENT})
list(JOIN CONFIG_CONTENT "\n" OLD_CMAKE_CONFIG_CONTENT)

install(FILES ${CMAKE_BINARY_DIR}/moonolith_config.makefile DESTINATION config)
install(FILES ${CMAKE_BINARY_DIR}/moonolith_config.cmake DESTINATION config)

# new style exported targets, this allows to use target_link_libraries(my_target
# ParMoonolith::par_moonolith)
install(
    EXPORT ParMoonolithTargets
    FILE ParMoonolithTargets.cmake
    NAMESPACE ParMoonolith::
    DESTINATION lib/cmake)

# ##############################################################################

include(CMakePackageConfigHelpers)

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

# install(SCRIPT "cmake/PostInstall.cmake")

add_custom_target(complete)
add_dependencies(complete par_moonolith par_moonolith_exec pm_examples)

if(MOONOLITH_ENABLE_BENCHMARK)
    add_dependencies(complete moonolith_bench)
endif()

if(PACKAGE_TESTS)
    add_dependencies(complete pm_test)
endif()

# ##############################################################################
