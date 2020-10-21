# Hello world
add_executable(example_hello_world EXCLUDE_FROM_ALL example_hello_world.cpp)
target_link_libraries(
    example_hello_world
    PRIVATE
    PRIVATE par_moonolith)

# Computation of intersection between meshes
add_executable(example_mesh_intersection EXCLUDE_FROM_ALL
               example_mesh_intersection.cpp)
target_link_libraries(example_mesh_intersection PRIVATE par_moonolith)

# Read and write for debugging
add_executable(example_read_and_write EXCLUDE_FROM_ALL
               example_read_and_write.cpp)
target_link_libraries(example_read_and_write PRIVATE par_moonolith)

# L2 projection example
add_executable(example_variational_transfer EXCLUDE_FROM_ALL
               example_variational_transfer.cpp)
target_link_libraries(example_variational_transfer PRIVATE par_moonolith)

# L2 projection example when master does not cover slave
add_executable(example_variational_transfer_no_covering EXCLUDE_FROM_ALL
               example_variational_transfer_no_covering.cpp)
target_link_libraries(example_variational_transfer_no_covering
                      PRIVATE par_moonolith)

# Example for depicting all elements and supported interactions
add_executable(example_illustrate_intersections EXCLUDE_FROM_ALL
               example_illustrate_intersections.cpp)
target_link_libraries(example_illustrate_intersections PRIVATE par_moonolith)

add_custom_target(pm_examples)
add_dependencies(
    pm_examples
    example_hello_world
    example_mesh_intersection
    example_read_and_write
    example_variational_transfer
    example_variational_transfer_no_covering
    example_illustrate_intersections)
