
list(APPEND CONFIGURATION_MODULES
    .
)


find_project_files(CMAKE_CURRENT_SOURCE_DIR CONFIGURATION_MODULES LOCAL_HEADERS LOCAL_SOURCES)


add_library(par_moonolith_configuration STATIC ${LOCAL_SOURCES})
target_include_directories(par_moonolith_configuration PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(par_moonolith_configuration par_moonolith_mpi par_moonolith_utils)

set_compiler_features(par_moonolith_configuration)

install(TARGETS par_moonolith_configuration
    RUNTIME DESTINATION bin
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
    )

install(FILES ${LOCAL_HEADERS} DESTINATION include)

set(MOONOLITH_LIBRARIES "${MOONOLITH_LIBRARIES};par_moonolith_configuration" PARENT_SCOPE)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}  ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")
