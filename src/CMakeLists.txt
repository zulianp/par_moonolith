
#################################################################################
#################################################################################
#################################################################################

set(MOONOLITH_MODULES 
	utils
	mpi
	tree
	tests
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

install(TARGETS par_moonolith #par_moonolith-shared
	RUNTIME DESTINATION bin 
	LIBRARY DESTINATION lib 
	ARCHIVE DESTINATION lib 
	)

install(FILES par_moonolith.hpp DESTINATION include)
