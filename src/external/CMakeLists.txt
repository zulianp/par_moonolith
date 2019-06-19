
# # find submodules
# find_path(MARS_DIR
#   NAMES "mars.hpp"
#   HINTS 
#       mars
#   PATH_SUFFIXES
#   NO_DEFAULT_PATH)


# if(MARS_DIR)
# 	message(STATUS "${MARS_DIR} found")
	
# 	list(APPEND EXTERNAL_MODULES
# 		mars
# 		mars_adapter
# 	)


# 	file(WRITE mars/mars_config.hpp "//FIXME\n#define WITH_MPI\n")

# 	find_project_files(CMAKE_CURRENT_SOURCE_DIR EXTERNAL_MODULES LOCAL_HEADERS LOCAL_SOURCES)

# 	add_library(par_moonolith_external STATIC ${LOCAL_SOURCES})
# 	target_include_directories(par_moonolith_external PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
	
	
# 	target_include_directories(par_moonolith_external PUBLIC 
# 		${CMAKE_CURRENT_SOURCE_DIR}/mars
# 		${CMAKE_CURRENT_SOURCE_DIR}/mars_adapter
# 	)

# 	target_link_libraries(par_moonolith_external par_moonolith_mesh par_moonolith_tree)

# 	install(TARGETS par_moonolith_external
# 		RUNTIME DESTINATION bin 
# 		LIBRARY DESTINATION lib 
# 		ARCHIVE DESTINATION lib 
# 		)

# 	install(FILES ${LOCAL_HEADERS} DESTINATION include)

# 	set(MOONOLITH_LIBRARIES "${MOONOLITH_LIBRARIES};par_moonolith_external" PARENT_SCOPE)

# 	set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++11 ${MOONOLITH_DEV_FLAGS}")
# 	set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")
# endif()
