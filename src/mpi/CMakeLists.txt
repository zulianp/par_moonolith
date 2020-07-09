list(APPEND MPI_MODULES
	.
)


find_project_files(CMAKE_CURRENT_SOURCE_DIR MPI_MODULES LOCAL_HEADERS LOCAL_SOURCES)


add_library(par_moonolith_mpi STATIC ${LOCAL_SOURCES})

target_include_directories(par_moonolith_mpi PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

if(MPI_C_INCLUDE_PATH)
	target_include_directories(par_moonolith_mpi PRIVATE ${MPI_C_INCLUDE_PATH})
	set(MOONOLITH_DEP_INCLUDES  "${MOONOLITH_DEP_INCLUDES};${MPI_C_INCLUDE_PATH}" PARENT_SCOPE)
endif()

if(MPI_CXX_INCLUDE_PATH)
	target_include_directories(par_moonolith_mpi PRIVATE ${MPI_CXX_INCLUDE_PATH})
	set(MOONOLITH_DEP_INCLUDES  "${MOONOLITH_DEP_INCLUDES};${MPI_CXX_INCLUDE_PATH}" PARENT_SCOPE)
endif()


set_compiler_features(par_moonolith_mpi)


target_link_libraries(par_moonolith_mpi ${MPI_LIBRARIES})
target_link_libraries(par_moonolith_mpi par_moonolith_utils par_moonolith_configuration)

install(TARGETS par_moonolith_mpi
	RUNTIME DESTINATION bin
	LIBRARY DESTINATION lib
	ARCHIVE DESTINATION lib
	)

install(FILES ${LOCAL_HEADERS} DESTINATION include)

set(MOONOLITH_LIBRARIES "${MOONOLITH_LIBRARIES};par_moonolith_mpi" PARENT_SCOPE)
set(MOONOLITH_DEP_LIBRARIES "${MOONOLITH_DEP_LIBRARIES};${MPI_LIBRARIES}" PARENT_SCOPE)



set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}  ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")
