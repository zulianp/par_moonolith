
list(APPEND MESH_MODULES
    .
)

find_project_files(CMAKE_CURRENT_SOURCE_DIR MESH_MODULES LOCAL_HEADERS LOCAL_SOURCES)

add_library(par_moonolith_visual STATIC ${LOCAL_SOURCES})
target_include_directories(par_moonolith_visual PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
# target_include_directories(par_moonolith_visual PUBLIC
    # ${CMAKE_CURRENT_SOURCE_DIR}/intersect
    # ${CMAKE_CURRENT_SOURCE_DIR}/project
    # ${CMAKE_CURRENT_SOURCE_DIR}/quadrature
    # ${CMAKE_CURRENT_SOURCE_DIR}/contact
    # ${CMAKE_CURRENT_SOURCE_DIR}/elements
    # ${CMAKE_CURRENT_SOURCE_DIR}/smoothing
# )

target_link_libraries(par_moonolith_visual par_moonolith_utils par_moonolith_intersection moonolith_opencl par_moonolith_mesh)

install(TARGETS par_moonolith_visual
    RUNTIME DESTINATION bin
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
    )

set_compiler_features(par_moonolith_visual)

install(FILES ${LOCAL_HEADERS} DESTINATION include)

set(MOONOLITH_LIBRARIES "${MOONOLITH_LIBRARIES};par_moonolith_visual" PARENT_SCOPE)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}  ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")
