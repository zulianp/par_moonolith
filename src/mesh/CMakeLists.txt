

list(APPEND LOCAL_HEADERS 
	moonolith_mesh.hpp
	moonolith_polygon.hpp
	)

list(APPEND LOCAL_SOURCES 
	moonolith_mesh.cpp
	moonolith_polygon.cpp
	moonolith_h_polytope.cpp
	)


add_library(par_moonolith_mesh STATIC ${LOCAL_SOURCES})
target_include_directories(par_moonolith_mesh PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(par_moonolith_mesh par_moonolith_utils par_moonolith_intersection moonolith_opencl )

install(TARGETS par_moonolith_mesh
	RUNTIME DESTINATION bin 
	LIBRARY DESTINATION lib 
	ARCHIVE DESTINATION lib 
	)

install(FILES ${LOCAL_HEADERS} DESTINATION include)

set(MOONOLITH_LIBRARIES "${MOONOLITH_LIBRARIES};par_moonolith_mesh" PARENT_SCOPE)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++11 ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")
