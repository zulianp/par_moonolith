file(GLOB_RECURSE LOCAL_HEADERS "${CMAKE_CURRENT_SOURCE_DIR}/*.hpp" )
file(GLOB_RECURSE LOCAL_SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp" )


add_library(par_moonolith_spatial_hashing STATIC ${LOCAL_SOURCES})

target_include_directories(par_moonolith_spatial_hashing PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(par_moonolith_spatial_hashing par_moonolith_utils par_moonolith_mpi)

install(TARGETS par_moonolith_spatial_hashing
	RUNTIME DESTINATION bin
	LIBRARY DESTINATION lib
	ARCHIVE DESTINATION lib
	)

set_compiler_features(par_moonolith_spatial_hashing)

install(FILES ${LOCAL_HEADERS} DESTINATION include)

set(MOONOLITH_LIBRARIES "${MOONOLITH_LIBRARIES};par_moonolith_spatial_hashing" PARENT_SCOPE)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}  ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")
