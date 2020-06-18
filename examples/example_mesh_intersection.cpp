
// general
#include "par_moonolith.hpp"

// specific
#include "moonolith_collection_manager.hpp"
#include "moonolith_intersect_polygons.hpp"
#include "moonolith_matlab_scripter.hpp"
#include "moonolith_mesh.hpp"
#include "moonolith_mesh_io.hpp"
#include "moonolith_one_master_one_slave_algorithm.hpp"

/// Run for instance with  `mpiexec -np 2 ./examples/example_mesh_intersection`
int main(int argc, char *argv[]) {
    using namespace moonolith;
    static const int Dim = 2;
    using MeshT = moonolith::Mesh<Real, Dim>;
    using ElemT = MeshT::Elem;
    using AlgoT = moonolith::OneMasterOneSlaveAlgorithm<Dim, MeshT>;
    using Adapter = AlgoT::Adapter;

    Moonolith::Init(argc, argv);

    // World by default
    Communicator comm;
    MeshT mesh(comm);

    // mesh is read only on one process
    if (comm.is_root()) {
        TriMeshReader<MeshT> reader;
        if (!reader.read("../examples/data/square_2.tri", mesh)) {
            error_logger() << "Could not read mesh" << std::endl;
            Moonolith::Abort();
        }
    }

    // // Visualize mesh with MatLab script
    // MatlabScripter script;
    // mesh.draw(script);
    // script.save("mesh_" + std::to_string(comm.rank()) + ".m");

    // create a smaller mesh
    Real scale_factor = 0.25;
    MeshT mesh_smaller(comm);
    mesh_smaller = mesh;
    mesh_smaller.scale(scale_factor);

    AlgoT algo(comm);
    algo.init_simple(mesh, mesh_smaller, 0.0);

    // Alternatively use

    // algo.init(
    //     // master mesh
    //     mesh,
    //     // slave mesh
    //     mesh_smaller,
    //     // tags every pair of blocks {master_tag, slave_tag}
    //     {{master_tag_i, slave_tag_j}},
    //     // search radius, expands the search outside the bounding volume of the element
    //     0.0);

    Polygon<Real, 2> m_poly, s_poly, isect;
    IntersectConvexPolygons<Real, 2> isect_algo;

    m_poly.resize(3);
    s_poly.resize(3);

    Real isect_area = 0.0;

    algo.compute([&](const Adapter &master, const Adapter &slave) -> bool {
        const ElemT &m = master.elem();
        const ElemT &s = slave.elem();

        const MeshT &m_mesh = master.collection();
        const MeshT &s_mesh = slave.collection();

        for (int i = 0; i < 3; ++i) {
            m_poly[i] = m_mesh.point(m.nodes[i]);
            s_poly[i] = s_mesh.point(s.nodes[i]);
        }

        if (isect_algo.apply(m_poly, s_poly, isect)) {
            isect_area += measure(isect);
        }

        return true;
    });

    comm.all_reduce(&isect_area, 1, MPI_SUM);

    if (comm.is_root()) {
        logger() << "isect_area: " << isect_area << " == " << (scale_factor * scale_factor) << std::endl;
    }

    return Moonolith::Finalize();
}
