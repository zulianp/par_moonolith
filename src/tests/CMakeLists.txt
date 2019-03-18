

# set(LOCAL_TESTS 
# 		moonolith_test_trees.cpp
# 		moonolith_test_mpi.cpp
# 		moonolith_run_tests.cpp
# 		moonolith_test_spatial_hashing.cpp
# 		moonolith_test_intersection.cpp
# 	)

# set(LOCAL_TEST_HEADERS
# 		moonolith_test_trees.hpp
# 		moonolith_test_mpi.hpp
# 		moonolith_run_tests.hpp
# 		moonolith_test_spatial_hashing.hpp
# 		moonolith_test_intersection.hpp
# 	)


list(APPEND TEST_MODULES 
	.
)

find_project_files(CMAKE_CURRENT_SOURCE_DIR TEST_MODULES UNIT_TESTS_HEADERS UNIT_TESTS_SOURCES)




# foreach(LOCAL_TEST ${LOCAL_TESTS})
# 		list(APPEND UNIT_TESTS_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/${LOCAL_TEST})
# endforeach(LOCAL_TEST)  



# foreach(LOCAL_TEST ${LOCAL_TEST_HEADERS})
# 		list(APPEND UNIT_TESTS_HEADERS ${CMAKE_CURRENT_SOURCE_DIR}/${LOCAL_TEST})
# endforeach(LOCAL_TEST)  

set(UNIT_TESTS_SOURCES ${UNIT_TESTS_SOURCES} PARENT_SCOPE)
set(UNIT_TESTS_HEADERS ${UNIT_TESTS_HEADERS} PARENT_SCOPE)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++11 ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")
