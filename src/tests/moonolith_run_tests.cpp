#include "moonolith_run_tests.hpp"
#include "moonolith_test_mpi.hpp"
#include "moonolith_test_trees.hpp"

namespace moonolith {
	void run_tests() {
		run_test_trees();
		run_test_mpi();
	}
}