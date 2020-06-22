

# list(APPEND LOCAL_HEADERS
# 	moonolith_assert.hpp
# 	moonolith_check_stream.hpp
# 	moonolith_describable.hpp
# 	moonolith_forward_declarations.hpp
# 	moonolith_input_stream.hpp
# 	moonolith_output_stream.hpp
# 	moonolith_profiler.hpp
# 	moonolith_serializable.hpp
# 	moonolith_static_math.hpp
# 	moonolith_stream.hpp
# 	moonolith_stream_utils.hpp
# 	moonolith_verbose_object.hpp
# 	)

# list(APPEND LOCAL_SOURCES
# 	moonolith_describable.cpp
# 	moonolith_input_stream.cpp
# 	# moonolith_output_stream.cpp
# 	# moonolith_stream.cpp
# 	moonolith_stream_utils.cpp
# 	moonolith_verbose_object.cpp
# 	moonolith_check_stream.cpp
# 	moonolith_serializable.cpp
# 	moonolith_profiler.cpp
# 	)


list(APPEND UTILS_MODULES
	.
)


find_project_files(CMAKE_CURRENT_SOURCE_DIR UTILS_MODULES LOCAL_HEADERS LOCAL_SOURCES)




add_library(par_moonolith_utils STATIC ${LOCAL_SOURCES})
target_include_directories(par_moonolith_utils PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(par_moonolith_utils PUBLIC ${CMAKE_BINARY_DIR})
target_link_libraries(par_moonolith_utils par_moonolith_mpi)

set_compiler_features(par_moonolith_utils)

install(TARGETS par_moonolith_utils
	RUNTIME DESTINATION bin
	LIBRARY DESTINATION lib
	ARCHIVE DESTINATION lib
	)

install(FILES ${LOCAL_HEADERS} DESTINATION include)

set(MOONOLITH_LIBRARIES "${MOONOLITH_LIBRARIES};par_moonolith_utils" PARENT_SCOPE)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}  ${MOONOLITH_DEV_FLAGS}")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} ${MOONOLITH_SPECIAL_DEBUG_FLAGS}")
