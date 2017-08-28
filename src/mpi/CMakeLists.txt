

list(APPEND LOCAL_HEADERS 
	moonolith_assign_functions.hpp
	moonolith_communicator.hpp
	moonolith_redistribute.hpp
	moonolith_sparse_matrix.hpp
	moonolith_synched_describable.hpp
	)

list(APPEND LOCAL_SOURCES 
	moonolith_communicator.cpp
	)

message(STATUS "[Status] par_moonolith_mpi available")
list(APPEND LOCAL_HEADERS moonolith_communicator.hpp)
list(APPEND LOCAL_SOURCES moonolith_communicator.cpp)

add_library(par_moonolith_mpi STATIC ${LOCAL_SOURCES})
target_include_directories(par_moonolith_mpi PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

target_include_directories(par_moonolith_mpi PRIVATE ${MPI_INCLUDE_DIRS})
target_link_libraries(par_moonolith_mpi ${MPI_LIBRARIES})
target_link_libraries(par_moonolith_mpi par_moonolith_utils)

install(TARGETS par_moonolith_mpi
	RUNTIME DESTINATION bin 
	LIBRARY DESTINATION lib 
	ARCHIVE DESTINATION lib 
	)

install(FILES ${LOCAL_HEADERS} DESTINATION include)

set(MOONOLITH_LIBRARIES "${MOONOLITH_LIBRARIES};par_moonolith_mpi" PARENT_SCOPE)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++11 ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -D_GLIBCXX_DEBUG -g")
