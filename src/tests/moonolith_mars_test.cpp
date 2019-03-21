#include "moonolith_mars_test.hpp"
#include "mars.hpp"

#include "moonolith_mesh_adapter.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_intersect_polygons.hpp"
#include "moonolith_intersect_polyhedra.hpp"
#include "moonolith_intersect_lines.hpp"
#include "moonolith_mars_mesh_adapter.hpp"

namespace moonolith {

	template<Integer Dim, Integer ManifoldDim>
	class IntersectData {};

	template<Integer Dim>
	class IntersectData<Dim, 1> {
	public:
		Line<double, Dim> poly_m, poly_s, poly_isect;
		IntersectLines<double, Dim> isect;
	};


	template<Integer Dim>
	class IntersectData<Dim, 2> {
	public:
		Polygon<double, Dim> poly_m, poly_s, poly_isect;
		IntersectConvexPolygons<double, Dim> isect;
	};

	template<>
	class IntersectData<3, 3> {
	public:
		Polyhedron<double> poly_m, poly_s, poly_isect;
		IntersectConvexPolyhedra<double> isect;
	};

	template<Integer Dim, Integer ManifoldDim>
	static double mars_compute_isect_measure(
		Communicator &comm,
		const mars::Mesh<Dim, ManifoldDim> &mesh_master,
		const mars::Mesh<Dim, ManifoldDim> &mesh_slave)
	{
		using MeshT = mars::Mesh<Dim, ManifoldDim>;
		using IntersectDataT = moonolith::IntersectData<Dim, ManifoldDim>;
		using Adapter = typename moonolith::SlaveBasedAlgorithm<Dim, MeshT>::Adapter;

		double elapsed = MPI_Wtime();

		SlaveBasedAlgorithm<Dim, MeshT> algo(comm);
		

		algo.init_simple(
			mesh_master,
			mesh_slave
		);

		IntersectDataT isect;

		double vol = 0.;


		elapsed = MPI_Wtime() - elapsed;
		logger() << "init: " << elapsed  << std::endl;

		////////////////////////////////////////////////////
		/////////////////// pair-wise method ///////////////////////
		elapsed = MPI_Wtime();
		
		algo.compute([&](const Adapter &master, const Adapter &slave) -> bool {
			auto &e_m = master.elem();
			auto &e_s = slave.elem();

			auto &m_m = master.mesh();
			auto &m_s = slave.mesh();

			make(m_m, e_m, isect.poly_m);
			make(m_s, e_s, isect.poly_s);

			if(isect.isect.apply(isect.poly_m, isect.poly_s, isect.poly_isect)) {
				vol += moonolith::measure(isect.poly_isect);
				return true;
			} else {
				return false;
			}
		});


		elapsed = MPI_Wtime() - elapsed;
		logger() << "time(master, slave): " << elapsed  << std::endl;
		logger() << "vol " << vol << std::endl;

		////////////////////////////////////////////////////
		/////////////////// many-to-one method ///////////////////////

		elapsed = MPI_Wtime();

		vol = 0.;
		algo.compute([&](const Storage<Adapter> &masters, const Adapter &slave) -> bool {
			auto &e_s = slave.elem();
			auto &m_s = slave.mesh();
			make(m_s, e_s, isect.poly_s);

			bool intersected = false;

			for(const auto &master : masters) {
				auto &e_m = master.elem();
				auto &m_m = master.mesh();
				make(m_m, e_m, isect.poly_m);
				
				if(isect.isect.apply(isect.poly_m, isect.poly_s, isect.poly_isect)) {
					vol += moonolith::measure(isect.poly_isect);
					intersected = true;
				} 
			}

			return intersected;
		});

		elapsed = MPI_Wtime() - elapsed;
		logger() << "time(vector<master>, slave): " << elapsed  << std::endl;
		logger() << "vol " << vol << std::endl;

		return vol;
	}

	static void run_mars_intersect_2()
	{
		Communicator comm;

		Integer res = 2;

		mars::Mesh2 mesh_master(true);

		if(comm.rank() == 0 || comm.is_alone()) {
			read_mesh("../src/external/mars/data/square_2.MFEM", mesh_master);
			mars::Bisection<mars::Mesh2> b(mesh_master);
			b.uniform_refine(res * 2);
			mesh_master.clean_up();

			// mars::write_mesh("mesh_m", mesh_master);
		}

		mars::Mesh2 mesh_slave(true);

		if(comm.rank() == 1 || comm.is_alone()) {
			read_mesh("../src/external/mars/data/square_2.MFEM", mesh_slave);
			mars::Bisection<mars::Mesh2> b(mesh_slave);
			b.uniform_refine(res * 3);
			mesh_slave.clean_up();

			// mars::write_mesh("mesh_s", mesh_slave);
		}

		logger() << "n_master " << mesh_master.n_elements() << " n_slave " << mesh_slave.n_elements() << " " << std::endl;
		auto area = mars_compute_isect_measure(comm, mesh_master, mesh_slave);

		if(comm.rank() == 1 || comm.is_alone()) {
			assert(approxeq(1., area, 1e-8));
		}
	}

	static void run_mars_intersect_3()
	{
		Communicator comm;

		Integer res = 1;

		mars::Mesh3 mesh_master(true);

		if(comm.rank() == 0 || comm.is_alone()) {
			read_mesh("../src/external/mars/data/cube_6.MFEM", mesh_master);
			mars::Bisection<mars::Mesh3> b(mesh_master);
			b.uniform_refine(res * 2);
			mesh_master.clean_up();

			mars::write_mesh("mesh_m", mesh_master);
		}

		mars::Mesh3 mesh_slave(true);

		if(comm.rank() == 1 || comm.is_alone()) {
			read_mesh("../src/external/mars/data/cube_6.MFEM", mesh_slave);
			mars::Bisection<mars::Mesh3> b(mesh_slave);
			b.uniform_refine(res * 3);
			mesh_slave.clean_up();

			mars::write_mesh("mesh_s", mesh_slave);
		}

		logger() << "n_master " << mesh_master.n_elements() << " n_slave " << mesh_slave.n_elements() << " " << std::endl;
		auto vol = mars_compute_isect_measure(comm, mesh_master, mesh_slave);

		if(comm.rank() == 1 || comm.is_alone()) {
			assert(approxeq(1., vol, 1e-8));
		}
	}

	static void run_mars_surf_intersect_2()
	{
		Communicator comm;

		Integer res = 2;

		mars::Mesh2 mesh_master(true);
		mars::Mesh<2, 1> surf_mesh_master(true);

		if(comm.rank() == 0 || comm.is_alone()) {
			read_mesh("../src/external/mars/data/square_2.MFEM", mesh_master);
			mars::mark_boundary(mesh_master);

			mars::Bisection<mars::Mesh2> b(mesh_master);
			b.uniform_refine(res);
			mesh_master.clean_up();

			mars::write_mesh("mesh_m", mesh_master);

			mesh_master.update_dual_graph(true);
			extract_surface(mesh_master, surf_mesh_master);
		}

		mars::Mesh2 mesh_slave(true);
		mars::Mesh<2, 1> surf_mesh_slave(true);

		if(comm.rank() == 1 || comm.is_alone()) {
			read_mesh("../src/external/mars/data/square_2.MFEM", mesh_slave);
			mars::mark_boundary(mesh_slave);
			
			mars::Bisection<mars::Mesh2> b(mesh_slave);
			b.uniform_refine(res * 3);
			mesh_slave.clean_up();

			mars::write_mesh("mesh_s", mesh_slave);

			mesh_slave.update_dual_graph(true);
			
			extract_surface(mesh_slave, surf_mesh_slave);

			// surf_mesh_slave.describe(logger());
		}

		
		logger() << "n_master " << surf_mesh_master.n_elements() << " n_slave " << surf_mesh_slave.n_elements() << " " << std::endl;
		double arclen = mars_compute_isect_measure(comm, surf_mesh_master, surf_mesh_slave);


		if(comm.rank() == 1 || comm.is_alone()) {
			assert(approxeq(4., arclen, 1e-8));
		}
	}

	static void run_mars_surf_intersect_3()
	{
		Communicator comm;

		Integer res = 2;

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

		
		logger() << "n_master " << surf_mesh_master.n_elements() << " n_slave " << surf_mesh_slave.n_elements() << " " << std::endl;
		double area = mars_compute_isect_measure(comm, surf_mesh_master, surf_mesh_slave);

		if(comm.rank() == 1 || comm.is_alone()) {
			assert(approxeq(6., area, 1e-8));
		}
	}


	void run_mars_test()
	{
		run_mars_intersect_2();
		run_mars_intersect_3();
		run_mars_surf_intersect_2();
		run_mars_surf_intersect_3();
	}

}
