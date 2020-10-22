
#include <cmath>
#include "moonolith_sparse_matrix.hpp"
#include "moonolith_stream_utils.hpp"
#include "moonolith_synched_describable.hpp"

#include "gtest/gtest.h"

using namespace moonolith;

TEST(MPITest, allgatherv) {
    Communicator world;
    // logger() << world << "test_allgatherv: begin" << std::endl;

    ByteOutputBuffer os;
    ByteInputBuffer is;

    int rank = world.rank();

    os << rank;

    world.all_gatherv(os, is);

    int recv_rank = -1;

    for (int i = 0; i < world.size(); ++i) {
        recv_rank << is;

        ASSERT_TRUE(i == recv_rank);
    }

    // logger() << world << "test_allgatherv: end" << std::endl;
}

TEST(MPITest, sparse_matrix) {
    Communicator world;

    // logger() << world << "test_sparse_matrix: begin" << std::endl;

    srand(world.rank());

    const Integer local_rows = 4;
    const Integer rows = local_rows * world.size();
    const Integer local_cols = 3;
    const Integer cols = local_cols * world.size();

    const Integer nnz = 9;

    SparseMatrix<Real> mat(world, rows, cols, local_rows, local_cols);

    Real expected_total = 0;

    for (Integer k = 0; k < nnz; ++k) {
        const int i = static_cast<Real>(rand()) / RAND_MAX * rows;
        const int j = static_cast<Real>(rand()) / RAND_MAX * cols;
        const Real value = i * cols + j;
        mat.add(i, j, value);
        expected_total += value;
    }

    // mat.synch_describe(logger());
    // // root_describe("---------------", world, logger());
    // logger() << std::flush;

    // mat.finalize(AddAssign<Real>());

    // mat.synch_describe(logger());
    // // root_describe("---------------", world, logger());

    // logger() << std::flush;

    // world.barrier();

    world.all_reduce(&expected_total, 1, MPISum());

    const Real actual = mat.sum();

    // root_describe("---------------", world, logger());
    // root_describe(expected_total, world, logger());
    // root_describe("---------------", world, logger());
    // root_describe(actual, world, logger());
    // root_describe("---------------", world, logger());

    // world.barrier();

    ASSERT_TRUE(std::abs(actual - expected_total) < 1e-16);

    // logger() << world << "test_sparse_matrix: end" << std::endl;
    // world.barrier();
    // world.abort();
}
