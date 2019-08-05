
list(APPEND LOCAL_HEADERS 
	opencl_adapter.hpp
	)

list(APPEND LOCAL_SOURCES 
	opencl_adapter.cpp
	)

add_library(moonolith_opencl STATIC ${LOCAL_SOURCES})
target_include_directories(moonolith_opencl PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(moonolith_opencl PUBLIC ${CMAKE_BINARY_DIR})

target_link_libraries(moonolith_opencl par_moonolith_core)

install(TARGETS moonolith_opencl
	RUNTIME DESTINATION bin 
	LIBRARY DESTINATION lib 
	ARCHIVE DESTINATION lib 
	)


install(FILES ${LOCAL_HEADERS} DESTINATION include)


list(APPEND OPENCL_KERNELS
	kernels
)

install(DIRECTORY ${OPENCL_KERNELS} DESTINATION include)

set(MOONOLITH_LIBRARIES "${MOONOLITH_LIBRARIES};moonolith_opencl" PARENT_SCOPE)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++11 ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")