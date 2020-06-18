
# Hello world
add_executable(example_hello_world EXCLUDE_FROM_ALL example_hello_world.cpp)
target_link_libraries(example_hello_world par_moonolith)

# Computation of intersection between meshes
add_executable(example_mesh_intersection EXCLUDE_FROM_ALL example_mesh_intersection.cpp)
target_link_libraries(example_mesh_intersection par_moonolith)
# Add more examples here and add target to dependecy list below
# ...

# Read and write for debugging
add_executable(example_read_and_write EXCLUDE_FROM_ALL example_read_and_write.cpp)
target_link_libraries(example_read_and_write par_moonolith)

add_custom_target(pm_examples)
add_dependencies(pm_examples example_hello_world example_mesh_intersection example_read_and_write)