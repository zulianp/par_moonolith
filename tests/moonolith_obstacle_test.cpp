#include <cmath>

#include "moonolith_intersect_ray_with_aabb.hpp"
#include "moonolith_stream_utils.hpp"

#include "gtest/gtest.h"

#include <iostream>

#include "par_moonolith.hpp"

#include "moonolith_collection_manager.hpp"
#include "moonolith_elem_shape.hpp"
#include "moonolith_element_adapter.hpp"
#include "moonolith_intersect_ray_with_polygon.hpp"
#include "moonolith_mesh.hpp"
#include "moonolith_n_tree_mutator_factory.hpp"
#include "moonolith_predicate.hpp"
#include "moonolith_ray_match.hpp"
#include "moonolith_tree.hpp"

#include "moonolith_mesh_io.hpp"

TEST(ObstacleTest, ray_aabb) {
    using namespace moonolith;

    Ray<Real, 3> ray{{0.000001, 0.000001, 0.2}, {0.0, 0.0, 1.0}};
    AABB<3, Real> aabb;

    aabb.set_min(0, 0.0);
    aabb.set_min(1, 0.0);
    aabb.set_min(2, 0.0);

    aabb.set_max(0, 1.0);
    aabb.set_max(1, 1.0);
    aabb.set_max(2, 1.0);

    IntersectRayWithAABB<Real, 3> isect;

    Real tmin = 0, tmax = 0;
    isect.apply(ray, aabb, tmin, tmax);

    ASSERT_NEAR(-0.2, tmin, StandardTol<Real>::value());
    ASSERT_NEAR(0.8, tmax, StandardTol<Real>::value());
}

template <int Dimension_>
struct RayCastingTraits {
    enum { Dimension = Dimension_ };
    using Mesh = moonolith::Mesh<moonolith::Real, Dimension>;
    using Bound = moonolith::AABB<Dimension, moonolith::Real>;
    using DataType = moonolith::ElementAdapter<Bound, Mesh>;
};

template <int Dimension_>
class RayCastingTree : public moonolith::Tree<RayCastingTraits<Dimension_>> {
public:
    static std::shared_ptr<RayCastingTree> New() {
        std::shared_ptr<RayCastingTree> ret = std::make_shared<RayCastingTree>();
        auto factory = std::make_shared<moonolith::NTreeMutatorFactory<RayCastingTree>>();

        factory->set_refine_params(20, 6);
        ret->set_mutator_factory(factory);
        return ret;
    }

    RayCastingTree() {}
};

TEST(ObstacleTest, ray_mesh) {
    using namespace moonolith;
    static const int Dimension = 3;

    using MeshT = moonolith::Mesh<Real, Dimension>;
    using Adapter = RayCastingTree<Dimension>::DataType;
    using Point = moonolith::Vector<Real, Dimension>;

    Communicator comm;

    // std::string path = "../examples/data/square_2.tri";
    std::string path = "../examples/data/square_200.tri";

    MeshT mesh(comm);

    // Mesh is read only on one process
    if (comm.is_root()) {
        TriMeshReader<MeshT> reader;
        if (!reader.read(path, mesh)) {
            error_logger() << "Could not read mesh at path: " << path << std::endl;
            Moonolith::Abort();
        }
    }

    auto f = [](const Point &p) -> Real { return 2 * (p[0] * p[0] + p[1] * p[1]); };

    for (Integer i = 0; i < mesh.n_nodes(); ++i) {
        mesh.point(i)[2] = f(mesh.point(i));
    }

    auto tree = RayCastingTree<Dimension>::New();

    for (Integer i = 0; i < mesh.n_elements(); ++i) {
        Adapter a(&mesh, i, i, 0, 0);
        tree->insert(a);
    }

    // tree->finalize();

    tree->refine();
    // tree->memory().compute_statistics();
    // tree->memory().describe(std::cout);

    Ray<Real, 3> ray{{0.52, 0.52, -0.2}, {0.0, 0.0, 1.0}};

    RayMatch<RayCastingTree<Dimension>> match(ray);

    tree->walk(match);

    if (match.success()) {
        // logger() << "found matches " << match.matches().size() << std::endl;
    } else {
        ASSERT_TRUE(false);
    }

    Polygon<Real, Dimension> poly;

    std::shared_ptr<Elem<Real, 2, 3>> elem;

    MatlabScripter script;
    script.close_all();
    script.hold_on();
    mesh.draw(script);

    IntersectRayWithPolygon<Real> isect;
    Vector<Real, Dimension> p;

    Line<Real, Dimension> line;
    line.p0 = ray.o;

    for (auto m_i : match.matches()) {
        auto &d = (*tree)[m_i];

        auto &e = d.elem();
        const MeshT &m = d.collection();

        int nn = e.nodes.size();
        poly.resize(nn);
        for (int i = 0; i < nn; ++i) {
            poly[i] = m.point(e.nodes[i]);
        }

        Real t;
        if (isect.apply(ray, poly, t, p)) {
            script.plot(p, "\'r*\'");
            line.p1 = p;
            script.plot(line, "\'g-o\'");
        }
    }

    // logger() << "n_tests: " << match.n_tests() << "\n";

    script.save("ray_casting.m");
}
