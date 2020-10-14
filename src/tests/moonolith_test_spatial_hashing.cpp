#include "par_moonolith.hpp"
#include "par_moonolith_hash_grid.hpp"

#include "gtest/gtest.h"

using namespace moonolith;

TEST(UniformHashGrid, Construct) { UniformHashGrid<2, Real> hash_grid; }
