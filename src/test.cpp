
#include <stdlib.h>
#include <iostream>

#ifndef NDEBUG
#include "moonolith_test_trees.hpp"
#endif

int main(int argc, char *argv[]) {
	(void) argc;
	(void) argv;
	
#ifdef NDEBUG
	run_tests();
#endif	
	
	return EXIT_SUCCESS;
}
