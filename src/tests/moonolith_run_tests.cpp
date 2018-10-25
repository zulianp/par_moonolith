#include "moonolith_run_tests.hpp"
#include "moonolith_test_mpi.hpp"
#include "moonolith_test_trees.hpp"
#include "moonolith_test_spatial_hashing.hpp"
#include "moonolith_test_intersection.hpp"

namespace moonolith {
	void run_tests() {
		run_test_intersection();
		run_test_trees();
		run_test_mpi();
		run_test_spatial_hashing();

	}
}