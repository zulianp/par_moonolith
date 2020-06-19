#include "moonolith_run_tests.hpp"
#include "moonolith_extended_dual_test.hpp"
#include "moonolith_function_space_test.hpp"
#include "moonolith_mesh_test.hpp"
#include "moonolith_smoothing_test.hpp"
#include "moonolith_test_interpolation.hpp"
#include "moonolith_test_intersection.hpp"
#include "moonolith_test_mpi.hpp"
#include "moonolith_test_spatial_hashing.hpp"
#include "moonolith_test_trees.hpp"

namespace moonolith {

    void run_tests() {
        extended_dual_test();
        run_test_interpolation();
        run_test_mpi();
        run_test_trees();
        run_test_spatial_hashing();
        run_test_intersection();
        run_mesh_test();
        run_smoothing_test();
        run_function_space_test();
    }

}  // namespace moonolith
