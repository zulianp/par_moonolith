
#include <stdlib.h>
#include <iostream>
#include <mpi.h>

// #ifndef NDEBUG
#include "moonolith_run_tests.hpp"
// #endif


#include "moonolith_stream_utils.hpp"
#include "moonolith_communicator.hpp"
#include "moonolith_profiler.hpp"

int main(int argc, char *argv[]) {
	(void) argc;
	(void) argv;

	using namespace moonolith;

	MPI_Init(&argc, &argv);

	MOONOLITH_PROFILING_BEGIN();

	const std::string log_file_opt = "-log_file";
	for(Integer i = 1; i < argc; ++i) {
		if(log_file_opt == argv[i]) {
			Logger::instance().set_use_file_stream("log_" + std::to_string(Communicator().rank()) + ".txt");
		}
	}
	
// #ifndef NDEBUG
	run_tests();
// #endif	
	

	MOONOLITH_PROFILING_END();
	return MPI_Finalize();
}
