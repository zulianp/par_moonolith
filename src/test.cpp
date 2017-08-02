
#include <stdlib.h>
#include <iostream>
#include <mpi.h>

#ifndef NDEBUG
#include "moonolith_test_trees.hpp"
#endif

int main(int argc, char *argv[]) {
	(void) argc;
	(void) argv;

	MPI_Init(&argc, &argv);
	
#ifndef NDEBUG
	using namespace moonolith;
	run_tests();
#endif	
	
	return MPI_Finalize();
}
