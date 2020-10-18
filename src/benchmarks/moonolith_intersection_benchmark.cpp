// moonolith_intersection_benchmark.cpp

#include "moonolith_build_quadrature.hpp"
#include "moonolith_convex_decomposition.hpp"
#include "moonolith_elem_hexahedron.hpp"
#include "moonolith_elem_polymorphic.hpp"
#include "moonolith_elem_tetrahedron.hpp"
#include "moonolith_graham_scan.hpp"
#include "moonolith_intersect_polyhedra.hpp"
#include "moonolith_intersect_polyhedra_impl.hpp"

#include <cmath>

#include <benchmark/benchmark.h>

using moonolith::Integer;
using moonolith::Real;

using Polyhedron = moonolith::Polyhedron<Real>;
using HPolytope3 = moonolith::HPolytope<Real, 3>;
using Point3 = moonolith::Vector<Real, 3>;

static void intersection_benchmark(benchmark::State& state) {
    Polyhedron p1;
    make_cube({0.0, 0.0, 0.0}, {1., 1., 1.}, p1);
    Point3 p2(0.5, 0.5, 0.5);

    HPolytope3 h;
    h.make(p1);

    for (auto _ : state) {
        benchmark::DoNotOptimize(h.contains(p2));
    }
}

BENCHMARK(intersection_benchmark);

// FIXME
// BENCHMARK_TEMPLATE(BM_MeshGeneration, 4);