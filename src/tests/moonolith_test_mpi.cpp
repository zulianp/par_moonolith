#include "moonolith_test_mpi.hpp"
#include "moonolith_sparse_matrix.hpp"
#include "moonolith_stream_utils.hpp"
#include "moonolith_synched_describable.hpp"
#include <cmath>

namespace moonolith {

	void test_allgatherv()
	{
		Communicator world;
		ByteOutputBuffer os;
		ByteInputBuffer is;

		int rank = world.rank();

		os << rank;

		world.all_gatherv(os, is);

		int recv_rank = -1;

		for(int i = 0; i < world.size(); ++i) {
			recv_rank << is;

			assert(i == recv_rank);
		}
	}


	void run_test_mpi()
	{
		// test_allgatherv();

		Communicator world;
		srand(world.rank());

		const Integer local_rows = 4;
		const Integer rows = local_rows * world.size();
		const Integer local_cols = 3;
		const Integer cols = local_cols * world.size();

		const Integer nnz = 9;

		SparseMatrix<Real> mat(world, rows, cols, local_rows, local_cols);

		Real expected_total = 0;

		for(Integer k = 0; k < nnz; ++k) {
			const int i = static_cast<Real>(rand())/RAND_MAX * rows;
			const int j = static_cast<Real>(rand())/RAND_MAX * cols;
			const Real value = i * cols + j;
			mat.add(i, j, value);
			expected_total += value;
		}

		mat.finalize(AddAssign<Real>());

		mat.synch_describe(logger());
		world.all_reduce(&expected_total, 1, MPISum());

		const Real actual = mat.sum();
		assert(std::abs(actual - expected_total) < 1e-16);

		root_describe(actual, world, logger());
	}
}