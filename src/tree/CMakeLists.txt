file(GLOB_RECURSE LOCAL_HEADERS "${CMAKE_CURRENT_SOURCE_DIR}/*.hpp" )
file(GLOB_RECURSE LOCAL_SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp" )


add_library(par_moonolith_tree STATIC ${LOCAL_SOURCES})

target_include_directories(par_moonolith_tree PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(par_moonolith_tree PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/datamanagement)
target_include_directories(par_moonolith_tree PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/detection)
target_include_directories(par_moonolith_tree PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/detection/navigator)
target_include_directories(par_moonolith_tree PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/detection/ntree)
target_include_directories(par_moonolith_tree PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/detection/ntreewithspan)
target_include_directories(par_moonolith_tree PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/detection/ntreewithtags)
target_include_directories(par_moonolith_tree PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/detection/queries)
target_include_directories(par_moonolith_tree PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/detection/search)

target_link_libraries(par_moonolith_tree par_moonolith_utils par_moonolith_mpi)

set_compiler_features(par_moonolith_tree)

install(TARGETS par_moonolith_tree
	RUNTIME DESTINATION bin
	LIBRARY DESTINATION lib
	ARCHIVE DESTINATION lib
	)

install(FILES ${LOCAL_HEADERS} DESTINATION include)

set(MOONOLITH_LIBRARIES "${MOONOLITH_LIBRARIES};par_moonolith_tree" PARENT_SCOPE)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}  ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")
