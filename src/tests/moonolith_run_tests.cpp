#include "moonolith_run_tests.hpp"
#include "moonolith_test_mpi.hpp"
#include "moonolith_test_trees.hpp"
#include "moonolith_test_spatial_hashing.hpp"
#include "moonolith_test_intersection.hpp"
#include "moonolith_mesh_test.hpp"
#include "moonolith_mars_test.hpp"
#include "moonolith_mars_project_test.hpp"
#include "moonolith_mars_quadrature_test.hpp"
#include "moonolith_smoothing_test.hpp"
#include "moonolith_mars_l2_transfer_test.hpp"

namespace moonolith {
	void run_tests() {
		// run_test_trees();
		// run_test_mpi();
		// run_test_spatial_hashing();

		// run_test_intersection();
		// run_mesh_test();
		// run_mars_project_test();
		// run_mars_test();
  //       run_mars_quadrature_test();
  //       run_smoothing_test();
        run_mars_l2_transfer_test();
	}
}
