
list(APPEND MESH_MODULES
	.
	intersect
	project
	quadrature
	elements
	contact
	smoothing
	volumetransfer
    assembly
    lowerdimtransfer
    volume2surface
    interpolation
    io
    nocovering
)

find_project_files(CMAKE_CURRENT_SOURCE_DIR MESH_MODULES LOCAL_HEADERS LOCAL_SOURCES)

add_library(par_moonolith_mesh STATIC ${LOCAL_SOURCES})
target_include_directories(par_moonolith_mesh PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(par_moonolith_mesh PUBLIC
	${CMAKE_CURRENT_SOURCE_DIR}/intersect
	${CMAKE_CURRENT_SOURCE_DIR}/project
	${CMAKE_CURRENT_SOURCE_DIR}/quadrature
    ${CMAKE_CURRENT_SOURCE_DIR}/contact
    ${CMAKE_CURRENT_SOURCE_DIR}/elements
    ${CMAKE_CURRENT_SOURCE_DIR}/smoothing
    ${CMAKE_CURRENT_SOURCE_DIR}/volumetransfer
    ${CMAKE_CURRENT_SOURCE_DIR}/assembly
    ${CMAKE_CURRENT_SOURCE_DIR}/lowerdimtransfer
    ${CMAKE_CURRENT_SOURCE_DIR}/volume2surface
    ${CMAKE_CURRENT_SOURCE_DIR}/interpolation
    ${CMAKE_CURRENT_SOURCE_DIR}/io
    ${CMAKE_CURRENT_SOURCE_DIR}/nocovering
    ${CMAKE_CURRENT_SOURCE_DIR}/..
)

target_link_libraries(par_moonolith_mesh par_moonolith_visual par_moonolith_utils par_moonolith_intersection moonolith_opencl par_moonolith_tree par_moonolith_mpi)

set_compiler_features(par_moonolith_mesh)

install(TARGETS par_moonolith_mesh
	RUNTIME DESTINATION bin
	LIBRARY DESTINATION lib
	ARCHIVE DESTINATION lib
	)

install(FILES ${LOCAL_HEADERS} DESTINATION include)

set(MOONOLITH_LIBRARIES "${MOONOLITH_LIBRARIES};par_moonolith_mesh" PARENT_SCOPE)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}  ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")
