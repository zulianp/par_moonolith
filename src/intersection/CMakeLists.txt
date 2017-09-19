

list(APPEND LOCAL_HEADERS 
	moonolith_aabb.hpp
	moonolith_bounding_volume_with_span.hpp
	moonolith_kdop.hpp
	)

list(APPEND LOCAL_SOURCES 
	moonolith_aabb.cpp
	moonolith_kdop.cpp
	)


add_library(par_moonolith_intersection STATIC ${LOCAL_SOURCES})
target_include_directories(par_moonolith_intersection PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(par_moonolith_intersection par_moonolith_utils)

install(TARGETS par_moonolith_intersection
	RUNTIME DESTINATION bin 
	LIBRARY DESTINATION lib 
	ARCHIVE DESTINATION lib 
	)

install(FILES ${LOCAL_HEADERS} DESTINATION include)

set(MOONOLITH_LIBRARIES "${MOONOLITH_LIBRARIES};par_moonolith_intersection" PARENT_SCOPE)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++11 ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")
