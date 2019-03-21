#ifndef MOONOLITH_MARS_MESH_ADAPTER_HPP
#define MOONOLITH_MARS_MESH_ADAPTER_HPP 

#include "mars.hpp"
#include "moonolith_mesh_adapter.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_line.hpp"

#include <numeric>

namespace moonolith {
	
	template<Integer Dim, Integer ManifoldDim>
	bool extract_surface(const mars::Mesh<Dim, ManifoldDim> &vol, mars::Mesh<Dim, ManifoldDim-1> &surf)
	{
		using namespace mars;

		assert(!vol.dual_graph().empty());

		if(vol.dual_graph().empty()) {
			std::cerr << "[Error] extract_surface(,) requires the dual_graph to be built in advance" << std::endl;
			return false;
		}

		std::vector<std::pair<Integer, Integer>> boundary_elems;

		Simplex<Dim, ManifoldDim-1> side;
		for(Integer i = 0; i < vol.n_elements(); ++i) {
			
			if(vol.is_active(i)) {
				const auto &e = vol.elem(i);
				const auto &adj = vol.dual_graph().adj(i);

				for(Integer side_num = 0; side_num < n_sides(e); ++side_num) {
					auto a  = adj[side_num];

					if(a < 0) {
						boundary_elems.emplace_back(i, side_num);
						
					} 
				}
			}

		}

		Integer surf_n_elems = boundary_elems.size();
		std::vector<Integer> node_index(vol.n_nodes(), 0);

		for(const auto &b : boundary_elems) {
			const auto &e = vol.elem(b.first);
			const auto side_num = b.second;

			e.side(side_num, side);

			// std::cout << e.side_tags[side_num] << std::endl;

			for(auto n : side.nodes) {
				node_index[n] = 1;
			}
		}

		Integer surf_n_nodes = std::accumulate(std::begin(node_index), std::end(node_index), 0);
			
		Integer cum_sum = 0;
		for(auto &n : node_index) {
			if(n == 1) {
				cum_sum += n;
				n = cum_sum;
			}
		}

		std::for_each(std::begin(node_index), std::end(node_index), [](Integer &v) {
			v -= 1;
		});

		surf.reserve(surf_n_elems, surf_n_nodes);


		const Integer vol_n_nodes = vol.n_nodes();
		for(Integer i = 0; i < vol_n_nodes; ++i) {
			if(node_index[i] >= 0) {
				surf.add_point(vol.point(i));
			}
		}

		for(const auto &b : boundary_elems) {
			const auto &vol_e = vol.elem(b.first);
			vol_e.side(b.second, side);

			for(auto &n : side.nodes) {
				assert(node_index[n] >= 0);
				n = node_index[n];
			}

			surf.add_elem(side);
			surf.tags().push_back(vol_e.side_tags[b.second]);
		}

		return true;
	}


	template<Integer Dim, Integer ManifoldDim>
	class MeshTraits< mars::Mesh<Dim, ManifoldDim> > {
	public:
		using Elem     = mars::Simplex<Dim, ManifoldDim>;
		using SideElem = mars::Simplex<Dim, ManifoldDim-1>; 
		using Mesh = mars::Mesh<Dim, ManifoldDim>;
		using Point = typename Mesh::Point;

		static const Elem &elem(const Mesh &mesh, const Integer handle) 
		{
			return mesh.elem(handle);
		}

		static Integer tag(const Mesh &mesh, const Integer handle)
		{
			return -1;
		}

		static Integer n_elements(const Mesh &mesh)
		{
			return mesh.n_elements();
		}

		static Integer elements_begin(const Mesh &mesh)
		{
			return 0;
		}

		static Integer elements_end(const Mesh &mesh)
		{
			return mesh.n_elements();
		}

		static Integer handle(const Mesh &mesh, const Integer element_index)
		{
			return element_index;
		}

		template<class Bound>
		static void fill_bound(const Mesh &mesh, const Integer handle, Bound &bound)
		{
			const auto &e = mesh.elem(handle);

			if(ManifoldDim < Dim) {
				Point p;
				static const double blow_up = 1e-10;

				for(const auto &n : e.nodes) {
					p = mesh.point(n);

					for(Integer d = 0; d < Dim; ++d) {
						p[d] += blow_up;
					}

					bound += p.values;

					for(Integer d = 0; d < Dim; ++d) {
						p[d] -= 2. * blow_up;
					}

					bound += p.values;
				}

			} else {
				for(const auto &n : e.nodes) {
					bound += mesh.point(n).values;
				}
			}
		}

		template<class Iterator>
		static void serialize(const Mesh &mesh, const Iterator &begin, const Iterator &end, OutputStream &os)
		{
			Integer n_elements = std::distance(begin, end);

			os << n_elements;

			std::vector<Integer> node_index(mesh.n_nodes(), 0);

			for(auto it = begin; it != end; ++it) {
				for(auto n : mesh.elem(*it).nodes) {
					node_index[n] = 1;
				}
			}

			Integer n_nodes = std::accumulate(std::begin(node_index), std::end(node_index), 0);

			os << n_nodes;

			Integer cum_sum = 0;
			for(auto &n : node_index) {
				if(n == 1) {
					cum_sum += n;
					n = cum_sum;
				}
			}

			// logger() << "outgoing: " << n_elements << ", " << n_nodes << std::endl;

			std::for_each(std::begin(node_index), std::end(node_index), [](Integer &v) {
				v -= 1;
			});

			//write points
			for(Integer i = 0; i < mesh.n_nodes(); ++i) {
				if(node_index[i] >= 0) {
					const auto &p = mesh.point(i);
					
					for(Integer d = 0; d < Dim; ++d) {
						os << p[d];
					}
				}
			}

			//write element connectivity
			for(auto it = begin; it != end; ++it) {
				for(auto n : mesh.elem(*it).nodes) {
					assert(node_index[n] >= 0);
					os << node_index[n];
				}
			}
		}

		static std::unique_ptr<Mesh> build(InputStream &is)
		{
			static const int NXE = ManifoldDim+1;

			auto m = moonolith::make_unique<Mesh>();

			Integer n_elements, n_nodes;
			is >> n_elements;
			is >> n_nodes;

			// logger() << "incoming: " << n_elements << ", " << n_nodes << std::endl;

			m->reserve(n_elements, n_nodes);

			Point p;
			for(Integer i = 0; i < n_nodes; ++i) {
				for(Integer d = 0; d < Dim; ++d) {
					is >> p[d];
				}

				m->add_point(p);
			}

			Elem elem;
			for(Integer i = 0; i < n_elements; ++i) {
				for(auto &n : elem.nodes) {
					is >> n;
				}

				m->add_elem(elem);
			}

			return m;
		}

	};

	void make(const mars::Mesh<2, 1> &mesh, const mars::Mesh<2, 1>::Elem &elem, Line<double, 2> &poly)
	{	
		const auto &p0 = mesh.point(elem.nodes[0]);
		const auto &p1 = mesh.point(elem.nodes[1]);

		poly.p0.x = p0[0];
		poly.p0.y = p0[1];

		poly.p1.x = p1[0];
		poly.p1.y = p1[1];
	}

	void make(const mars::Mesh2 &mesh, const mars::Mesh2::Elem &elem, Polygon<double, 2> &poly)
	{
		poly.resize(mars::n_nodes(elem));

		for(Integer i = 0; i < mars::n_nodes(elem); ++i) {
			const  auto &p = mesh.point(elem.nodes[i]);
			poly[i].x = p[0];
			poly[i].y = p[1];
		}
	}

	void make(const mars::Mesh<3, 2> &mesh, const mars::Mesh<3, 2>::Elem &elem, Polygon<double, 3> &poly)
	{
		poly.resize(mars::n_nodes(elem));

		for(Integer i = 0; i < mars::n_nodes(elem); ++i) {
			const auto &p = mesh.point(elem.nodes[i]);

			poly.points[i].x = p[0];
			poly.points[i].y = p[1];
			poly.points[i].z = p[2];
		}
	}

	void make(const mars::Mesh3 &mesh, const mars::Mesh3::Elem &elem, Polyhedron<double> &poly)
	{
		poly.el_ptr.resize(4 + 1);
		poly.el_index.resize(12);
		poly.points.resize(4);

		poly.type = Polyhedron<double>::TET;

		poly.el_ptr[0] = 0;
		poly.el_ptr[1] = 3;
		poly.el_ptr[2] = 6;
		poly.el_ptr[3] = 9;
		poly.el_ptr[4] = 12;

		for(Integer i = 0; i < mars::n_nodes(elem); ++i) {
			const  auto &p = mesh.point(elem.nodes[i]);
			poly.points[i].x = p[0];
			poly.points[i].y = p[1];
			poly.points[i].z = p[2];
		}

        poly.el_index[0] = 0;
        poly.el_index[1] = 2;
        poly.el_index[2] = 1;
   
        poly.el_index[3] = 0;
        poly.el_index[4] = 3;
        poly.el_index[5] = 2;
   
        poly.el_index[6] = 0;
        poly.el_index[7] = 1;
        poly.el_index[8] = 3;
   
        poly.el_index[9] = 1;
        poly.el_index[10] = 2;
        poly.el_index[11] = 3;
		       
	}

	void make(const mars::Mesh<4, 3> &mesh, const mars::Mesh<4, 3>::Elem &elem, Polyhedron4<double> &poly)
	{
		poly.el_ptr.resize(4 + 1);
		poly.el_index.resize(12);
		poly.points.resize(4);

		poly.type = Polyhedron4<double>::TET;

		poly.el_ptr[0] = 0;
		poly.el_ptr[1] = 3;
		poly.el_ptr[2] = 6;
		poly.el_ptr[3] = 9;
		poly.el_ptr[4] = 12;

		for(Integer i = 0; i < mars::n_nodes(elem); ++i) {
			const  auto &p = mesh.point(elem.nodes[i]);
			poly.points[i].x = p[0];
			poly.points[i].y = p[1];
			poly.points[i].z = p[2];
			poly.points[i].w = p[3];
		}

        poly.el_index[0] = 0;
        poly.el_index[1] = 2;
        poly.el_index[2] = 1;
   
        poly.el_index[3] = 0;
        poly.el_index[4] = 3;
        poly.el_index[5] = 2;
   
        poly.el_index[6] = 0;
        poly.el_index[7] = 1;
        poly.el_index[8] = 3;
   
        poly.el_index[9] = 1;
        poly.el_index[10] = 2;
        poly.el_index[11] = 3;
		       
	}

}

#endif //MOONOLITH_MARS_MESH_ADAPTER_HPP
