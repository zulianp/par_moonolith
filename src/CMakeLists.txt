
#################################################################################
#################################################################################
#################################################################################

set(MOONOLITH_MODULES 
	utils
	mpi
	tree
	intersection
	tests
	opencl
	spatialhashing
	mesh
	)

FOREACH(MODULE ${MOONOLITH_MODULES})
		add_subdirectory("${MODULE}")
ENDFOREACH(MODULE)  

set(UNIT_TESTS_SOURCES "${UNIT_TESTS_SOURCES}" PARENT_SCOPE)
set(UNIT_TESTS_HEADERS "${UNIT_TESTS_HEADERS}" PARENT_SCOPE)
#################################################################################
#################################################################################
#################################################################################

add_library(par_moonolith STATIC ${MOONOLITH_ROOT_PATH}/par_moonolith.cpp)
target_link_libraries(par_moonolith ${MOONOLITH_LIBRARIES})
target_include_directories(par_moonolith PUBLIC .)

install(TARGETS par_moonolith 
	RUNTIME DESTINATION bin 
	LIBRARY DESTINATION lib 
	ARCHIVE DESTINATION lib 
	)

install(FILES par_moonolith.hpp DESTINATION include)


set(MOONOLITH_MODULES ${MOONOLITH_MODULES} PARENT_SCOPE)
set(MOONOLITH_LIBRARIES ${MOONOLITH_LIBRARIES} PARENT_SCOPE)

set(MOONOLITH_DEP_INCLUDES ${MOONOLITH_DEP_INCLUDES} PARENT_SCOPE)
set(MOONOLITH_DEP_LIBRARIES ${MOONOLITH_DEP_LIBRARIES} PARENT_SCOPE)
