#include "moonolith_mars_project_test.hpp"

#include "mars.hpp"

#include "moonolith_mesh_adapter.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_intersect_polygons.hpp"
#include "moonolith_intersect_polyhedra.hpp"
#include "moonolith_intersect_lines.hpp"
#include "moonolith_mars_mesh_adapter.hpp"
#include "moonolith_intersect_polygon_with_h_polyhedron.hpp"
#include "moonolith_intersect_polyline_with_convex_polygon.hpp"
#include "moonolith_project_convex_polygons.hpp"
#include "moonolith_project_polygons.hpp"
#include "moonolith_contact.hpp"


namespace moonolith {
	template<int Dim, int ManifoldDim>
	class ProjectData {
	public:
        using Trafo = moonolith::AffineTransform<double, Dim-1, Dim>;
        
        AffineContact<double, Dim> contact;
        std::shared_ptr<Trafo> trafo_m, trafo_s;

        ProjectData()
        {
            trafo_m = std::make_shared<Trafo>();
            trafo_s = std::make_shared<Trafo>(); 

            contact.trafo_master = trafo_m;
            contact.trafo_slave  = trafo_s;

            contact.q_rule.points  = { { 0., 0.} };
            contact.q_rule.weights = { 1.};
        }

		template<class Adapter>
		double compute(Adapter &master, Adapter &slave)
		{
            auto &e_m = master.elem();
            auto &e_s = slave.elem();

            auto &m_m = master.collection();
            auto &m_s = slave.collection();

            make(m_m, e_m, contact.master);
            make(m_s, e_s, contact.slave);

            make_transform(m_m, e_m, *trafo_m);
            make_transform(m_s, e_s, *trafo_s);

            if(contact.compute()) {
                return contact.q_slave.weights[0] * moonolith::measure(contact.slave);
            }

			return 0.;
		}
	};


	// template<>
	// class ProjectData<3, 2> {
	// public:

	// 	using Polygon3 = moonolith::Polygon<double, 3>;

	// 	template<class Adapter>
	// 	double compute(Adapter &master, Adapter &slave)
	// 	{
	// 		auto &e_m = master.elem();
	// 		auto &e_s = slave.elem();

	// 		auto &m_m = master.collection();
	// 		auto &m_s = slave.collection();

	// 		make(m_m, e_m, poly_m);
	// 		make(m_s, e_s, poly_s);

	// 		Plane<double, 3> p;
	// 		p.p = {1.1, 0., 0.};
	// 		p.n = {-1,  0., 0.};

	// 		if(project.project_intersect_and_map_quadrature(
	// 			poly_m,
	// 			poly_s,
	// 			p,
	// 			q_ref,
	// 			// q_m,
	// 			q_s)
	// 		) {
				
	// 			double ret = 0.;
	// 			for(const auto &w : q_s.weights) {
	// 				ret += w;
	// 			}

	// 			return ret;// * moonolith::measure(poly_s);
	// 		} else {
	// 			return 0.;
	// 		}
	// 	}

	// 	ProjectData()
	// 	{
	// 		q_ref.points = { {0., 0.} };
	// 		q_ref.weights = { 1. };
	// 	}

	// 	Quadrature2<double> q_ref;
	// 	Quadrature3<double> q_m, q_s;
	// 	Polygon3 poly_m, poly_s, poly_isect;
	// 	// ProjectConvexPolygons<double> project;
	// 	ProjectPolygons<double> project;
	// };



	template<Integer Dim, Integer ManifoldDim>
	static double mars_compute_project_measure(
		Communicator &comm,
		const mars::Mesh<Dim, ManifoldDim> &mesh_master,
		const mars::Mesh<Dim, ManifoldDim> &mesh_slave,
		const double blow_up)
	{
		using MeshT = mars::Mesh<Dim, ManifoldDim>;
		using ProjectDataT = moonolith::ProjectData<Dim, ManifoldDim>;
		using Adapter = typename moonolith::ManyMastersOneSlaveAlgorithm<Dim, MeshT>::Adapter;

		double elapsed = MPI_Wtime();

		auto cm = std::make_shared<CollectionManager<MeshT>>();
		ManyMastersOneSlaveAlgorithm<Dim, MeshT> algo(comm, cm);
		

		algo.init_simple(
			mesh_master,
			mesh_slave,
			blow_up
		);

		ProjectDataT isect;

		double vol = 0.;


		elapsed = MPI_Wtime() - elapsed;
		logger() << "init: " << elapsed  << std::endl;
		
		elapsed = MPI_Wtime();
		
		algo.compute([&](const Adapter &master, const Adapter &slave) -> bool {
			auto v = isect.compute(master, slave);

			if(v == 0.) return false;

			vol += v;
			return true;
		});

		comm.all_reduce(&vol, 1, MPISum());

		elapsed = MPI_Wtime() - elapsed;
		logger() << "time(master, slave): " << elapsed  << std::endl;
		logger() << "vol " << vol << std::endl;

		return vol;
	}

	static void run_mars_surf_intersect_3()
	{

        logger() << " project test " << std::endl;
		Communicator comm;

		Integer res = 1;

		mars::Mesh3 mesh_master(true);
		mars::Mesh<3, 2> surf_mesh_master(true);

		if(comm.rank() == 0 || comm.is_alone()) {
			read_mesh("../src/external/mars/data/cube_6.MFEM", mesh_master);
			mars::mark_boundary(mesh_master);

			mars::Bisection<mars::Mesh3> b(mesh_master);
			b.uniform_refine(res);
			mesh_master.clean_up();

			mars::write_mesh("mesh_m", mesh_master);

			mesh_master.update_dual_graph(true);
			extract_surface(mesh_master, surf_mesh_master);
		}

		mars::Mesh3 mesh_slave(true);
		mars::Mesh<3, 2> surf_mesh_slave(true);

		if(comm.rank() == 1 || comm.is_alone()) {
			read_mesh("../src/external/mars/data/cube_6.MFEM", mesh_slave);
			mars::mark_boundary(mesh_slave);
			
			mars::Bisection<mars::Mesh3> b(mesh_slave);
			b.uniform_refine(res * 3);
			mesh_slave.clean_up();

			mars::write_mesh("mesh_s", mesh_slave);

			mesh_slave.update_dual_graph(true);
			
			extract_surface(mesh_slave, surf_mesh_slave);

			// surf_mesh_slave.describe(logger());
		}

		//shift mesh in x direction
		for(Integer i = 0; i < surf_mesh_slave.n_nodes(); ++i) {
			surf_mesh_slave.point(i)(0) += 1.1;
		}

		
		logger() << "n_master " << surf_mesh_master.n_elements() << " n_slave " << surf_mesh_slave.n_elements() << " " << std::endl;
		double area = mars_compute_project_measure(comm, surf_mesh_master, surf_mesh_slave, 0.1001);

		if(comm.rank() == 1 || comm.is_alone()) {
			assert(approxeq(1., area, 1e-8));
		}
	}

	void run_mars_project_test()
	{
		run_mars_surf_intersect_3();
	}
}
