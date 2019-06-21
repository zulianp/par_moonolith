#ifndef MOONOLITH_MESH_HPP
#define MOONOLITH_MESH_HPP

#include "par_moonolith_config.hpp"
#include "moonolith_serializable.hpp"
#include "moonolith_expanding_array.hpp"
#include "moonolith_vector.hpp"
#include "moonolith_communicator.hpp"
#include "moonolith_output_stream.hpp"
#include "moonolith_input_stream.hpp"
#include "moonolith_check_stream.hpp"
#include "moonolith_elem_type.hpp"
#include "moonolith_elem.hpp"
#include "moonolith_elem_segment.hpp"
#include "moonolith_elem_triangle.hpp"
#include "moonolith_elem_quad.hpp"
#include "moonolith_elem_tetrahedron.hpp"
#include "moonolith_elem_hexahedron.hpp"
#include "moonolith_function_space.hpp"

#include <numeric>
#include <vector>

namespace moonolith {

	template<typename T>
	class MakeNormal {
	public:

		static void apply(
			const ElemType &,
			const Storage<Integer> &,
			const Storage<Vector<T, 1>> &,
			Vector<T, 1> &n)
		{
			n.x = 1.0;
		}

		static void apply(
			const ElemType &type,
			const Storage<Integer> &nodes,
			const Storage<Vector<T, 2>> &points,
			Vector<T, 2> &n)
		{
			using std::swap;
			
			switch(type) {
				case EDGE2:
				case EDGE3:
				{
					const auto &p1 = points[nodes[0]];
					const auto &p2 = points[nodes[1]];
					n = p2 - p1;
					swap(n.x, n.y);
					n.x = -n.x;
					n /= length(n);
				}

				default: break;
			}
		}

		static void apply(
			const ElemType &type,
			const Storage<Integer> &nodes,
			const Storage<Vector<T, 3>> &points,
			Vector<T, 3> &n)
		{
			switch(type) {

				case TRI3:
				case TRI6:
				{
					const auto &p1 = points[nodes[0]];
					const auto &p2 = points[nodes[1]];
					const auto &p3 = points[nodes[2]];

					n = cross(p2 - p1, p3 - p1);
					n /= length(n);
					break;
				}

				case QUAD4:
				case QUAD8:
				{
					const auto &p1 = points[nodes[0]];
					const auto &p2 = points[nodes[1]];
					const auto &p3 = points[nodes[3]];

					n = cross(p2 - p1, p3 - p1);
					n /= length(n);
					break;
				}

				default: break;
			}
		}
	};

	template<typename T>
	class MakeElement {
	public:

		template<class E, int CoDim>
		static void apply(
            const int e_type,
			const E &e,
			const Storage<Vector<T, CoDim>> &points,
			std::shared_ptr< Elem<T, 1, CoDim> > &elem)
		{
			switch(e_type)
			{
				case EDGE1:
				{
					using ElemT = moonolith::Segment<T, 0, CoDim>;

					auto edge = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < 2; ++i) {
						edge->point(i) = points[e.nodes[i]];
					}

					edge->node(0) = edge->point(0) + edge->point(1);
					edge->node(0) *= 0.5;

					elem = edge;
					break;
				}
				case EDGE2:
				{
					using ElemT = moonolith::Segment<T, 1, CoDim>;
					
					auto edge = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < ElemT::NNodes; ++i) {
						edge->node(i) = points[e.nodes[i]];
					}

					elem = edge;
					break;
				}
				case EDGE3:
				{
					using ElemT = moonolith::Segment<T, 2, CoDim>;

					auto edge = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < ElemT::NNodes; ++i) {
						edge->node(i) = points[e.nodes[i]];
					}

					edge->set_affine(e.is_affine);
					elem = edge;
					break;
				}

				default:
				{
					assert(false && "implement me");
				}
			}
		}

		template<class E, int CoDim>
		static void apply(
            const int e_type,
			const E &e,
			const Storage<Vector<T, CoDim>> &points,
			std::shared_ptr< Elem<T, 2, CoDim> > &elem)
		{
			switch(e_type)
			{
				case TRI1:
				{
					using ElemT = moonolith::Triangle<T, 0, CoDim>;

					auto triangle = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < 3; ++i) {
						triangle->point(i) = points[e.nodes[i]];
					}

					triangle->node(0) = triangle->point(0) + triangle->point(1) + triangle->point(2);
					triangle->node(0) *= 1./3.;

					elem = triangle;
					break;
				}

				case TRI3:
				{
					using ElemT = moonolith::Triangle<T, 1, CoDim>;

					auto triangle = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < ElemT::NNodes; ++i) {
						triangle->node(i) = points[e.nodes[i]];
					}

					elem = triangle;
					break;
				}

				case TRI6:
				{
					using ElemT = moonolith::Triangle<T, 2, CoDim>;

					auto triangle = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < ElemT::NNodes; ++i) {
						triangle->node(i) = points[e.nodes[i]];
					}

					triangle->set_affine(e.is_affine);
					elem = triangle;
					break;
				}

				/////////////////////////////////////////////////////////

				case QUAD1:
				{
					using ElemT = moonolith::Quad<T, 0, CoDim>;

					auto quad = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < 4; ++i) {
						quad->point(i) = points[e.nodes[i]];
					}

					quad->node(0) =  quad->point(0);
					quad->node(0) += quad->point(1);
					quad->node(0) += quad->point(2);
					quad->node(0) += quad->point(3);
					quad->node(0) *= 1./4.;

					elem = quad;
					break;
				}

				case QUAD4:
				{
					using ElemT = moonolith::Quad<T, 1, CoDim>;

					auto quad = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < ElemT::NNodes; ++i) {
						quad->node(i) = points[e.nodes[i]];
					}

					quad->set_affine(e.is_affine);
					elem = quad;
					break;
				}

				case QUAD8:
				{
					using ElemT = moonolith::Quad<T, 2, CoDim>;

					auto quad = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < ElemT::NNodes; ++i) {
						quad->node(i) = points[e.nodes[i]];
					}

					quad->set_affine(e.is_affine);
					elem = quad;
					break;
				}
			}
		}

		template<class E, int CoDim>
		static void apply(
            const int e_type,
			const E &e,
			const Storage<Vector<T, CoDim>> &points,
			std::shared_ptr< Elem<T, 3, CoDim> > &elem)
		{
			switch(e_type)
			{
				case TET1:
				{
					using ElemT = moonolith::Tetrahedron<T, 0, CoDim>;

					auto tet = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < 4; ++i) {
						tet->point(i) = points[e.nodes[i]];
					}

					tet->node(0) =  tet->point(0);
					tet->node(0) += tet->point(1);
					tet->node(0) += tet->point(2);
					tet->node(0) += tet->point(3);
					tet->node(0) *= 1./4.;

					elem = tet;
					break;
				}

				case TET4:
				{
					using ElemT = moonolith::Tetrahedron<T, 1, CoDim>;

					auto tet = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < ElemT::NNodes; ++i) {
						tet->node(i) = points[e.nodes[i]];
					}

					elem = tet;
					break;
				}

				case TET10:
				{
					using ElemT = moonolith::Tetrahedron<T, 2, CoDim>;

					auto tet = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < ElemT::NNodes; ++i) {
						tet->node(i) = points[e.nodes[i]];
					}

					tet->set_affine(e.is_affine);
					elem = tet;
					break;
				}

				/////////////////////////////////////////////////////////

				case HEX1:
				{
					using ElemT = moonolith::Hexahedron<T, 0, CoDim>;
					auto hex = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < 8; ++i) {
						hex->point(i) = points[e.nodes[i]];
					}

					hex->node(0) =  hex->point(0);
					for(std::size_t i = 1; i < 8; ++i) {
						hex->node(0) += hex->point(i);
					}

					hex->node(0) *= 1./8.;

					elem = hex;
					break;
				}

				case HEX8:
				{
					using ElemT = moonolith::Hexahedron<T, 1, CoDim>;

					auto hex = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < ElemT::NNodes; ++i) {
						hex->node(i) = points[e.nodes[i]];
					}

					hex->set_affine(e.is_affine);
					elem = hex;
					break;
				}

				case HEX27:
				{
					using ElemT = moonolith::Hexahedron<T, 2, CoDim>;

					auto hex = std::make_shared<ElemT>();

					for(std::size_t i = 0; i < ElemT::NNodes; ++i) {
						hex->node(i) = points[e.nodes[i]];
					}

					hex->set_affine(e.is_affine);
					elem = hex;
					break;
				}
			}
		}
	};

	template<typename T, int Dim_>
	class Mesh {
	public:
		static const int Dim = Dim_;

		using Point = moonolith::Vector<T, Dim>;

		class Elem {
		public:
			int type;
			int block;
			Integer global_idx;
			Storage<Integer> nodes;
			bool is_affine;

			Elem()
			: type(-1), block(-1), global_idx(-1), nodes(), is_affine(false)
			{}

			inline Integer node(const Integer idx) const
			{
				return nodes[idx];
			}

			inline Integer n_nodes() const
			{
				return nodes.size();
			}

			inline void normal(const Storage<Point> &points, Vector<T, Dim> &n) const
			{
				MakeNormal<T>::apply(ElemType(type), nodes, points, n);
			}

			template<int PreDim>
			inline void make_element(const Storage<Point> &points, std::shared_ptr< moonolith::Elem<T, PreDim, Dim> > &e_ptr) const
			{
				MakeElement<T>::apply(type, *this, points, e_ptr);
			}

            template<int PreDim>
            inline void make_element(const FEType fe_type, const Storage<Point> &points, std::shared_ptr< moonolith::Elem<T, PreDim, Dim> > &e_ptr) const
            {
                MakeElement<T>::apply(fe_type, *this, points, e_ptr);
            }
		};

		template<class Bound>
		void fill_bound(const Integer handle, Bound &bound, const T blow_up) const
		{
			const auto &e = this->elem(handle);
			const auto nne = e.n_nodes();

			if(blow_up != 0.0) {
				
				Point p, q;
				
				Vector<T, Dim> nn;
				fill(nn, 1.0);

				e.normal(this->nodes_, nn);

				for(Integer i = 0; i < nne; ++i) {
					
					auto n = e.node(i);
					q = this->point(n);

					for(Integer d = 0; d < Dim; ++d) {
						p[d] = q[d] + blow_up * nn[d];
					}

					bound += p;

					for(Integer d = 0; d < Dim; ++d) {
						p[d] = q[d] - blow_up * nn[d];
					}

					bound += p;
				}

			} else {

				for(Integer i = 0; i < nne; ++i) {
					auto n = e.node(i);
					bound += this->point(n);
				}
			}
		}

		template<class Iterator>
		void serialize(const Iterator &begin, const Iterator &end, OutputStream &os) const
		{
			CHECK_STREAM_WRITE_BEGIN("serialize", os);

			Integer n_elements = std::distance(begin, end);

			os << n_elements;

			std::vector<Integer> node_index(this->n_nodes(), 0);

			for(auto it = begin; it != end; ++it) {
				const auto &e = this->elem(*it);

				const auto enn = e.n_nodes();

				for(Integer i = 0; i < enn; ++i) {
					node_index[e.node(i)] = 1; 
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

			std::for_each(std::begin(node_index), std::end(node_index), [](Integer &v) {
				v -= 1;
			});

			//write points
			for(Integer i = 0; i < this->n_nodes(); ++i) {
				if(node_index[i] >= 0) {
					const auto &p = this->point(i);
					
					for(Integer d = 0; d < Dim; ++d) {
						os << p[d];
					}
				}
			}

			//write element connectivity
			for(auto it = begin; it != end; ++it) {
				const auto &e = this->elem(*it);
				Integer nne = e.n_nodes();

				os << nne;
				os << e.block;
				os << e.global_idx;
				os << e.type;
				os << e.is_affine;

				const auto enn = e.n_nodes();
				for(Integer i = 0; i < enn; ++i) {
					auto n = e.node(i);
					assert(node_index[n] >= 0);
					os << node_index[n];
				}
			}

			CHECK_STREAM_WRITE_END("serialize", os);
		}

		void build(InputStream &is)
		{
			CHECK_STREAM_READ_BEGIN("serialize", is);

			Integer n_elements, n_nodes;
			is >> n_elements;
			is >> n_nodes;

			this->resize(n_elements, n_nodes);

			for(Integer i = 0; i < n_nodes; ++i) {
				auto &p = nodes_[i];

				for(Integer d = 0; d < Dim; ++d) {
					is >> p[d];
				}
			}

			elements_.resize(n_elements);

			for(Integer i = 0; i < n_elements; ++i) {
				auto &e = this->elem(i);

				Integer nne = -1;

				is >> nne;
				is >> e.block;
				is >> e.global_idx;
				is >> e.type;
				is >> e.is_affine;

				e.nodes.resize(nne);

				for(auto &n : e.nodes) {
					is >> n;
				}
			}

			CHECK_STREAM_READ_END("serialize", is);
		}

		Mesh(const Communicator &comm)
		: comm_(comm.get())
		{}

		inline void reserve(const Integer n_elems, const Integer n_points)
		{
			elements_.reserve(n_elems);
			nodes_.reserve(n_points);
		}

		inline void resize(const Integer n_elems, const Integer n_points)
		{
			elements_.resize(n_elems);
			nodes_.resize(n_points);
		}

		inline void clear()
		{
			elements_.clear();
			nodes_.clear();
		}

		inline Integer n_nodes() const
		{
			return nodes_.size();
		}

		inline Integer n_elements() const
		{
			return elements_.size();
		}

		inline Elem &elem(const Integer idx)
		{
			assert(idx < n_elements());
			return elements_[idx];
		}

		inline const Elem &elem(const Integer idx) const
		{
			assert(idx < n_elements());
			return elements_[idx];
		}

		inline Point &point(const Integer idx)
		{
			assert(idx < n_nodes());
			return nodes_[idx];
		}

		inline const Point &point(const Integer idx) const
		{
			assert(idx < n_nodes());
			return nodes_[idx];
		}

		inline Storage<Point> &nodes()
		{
			return nodes_;
		}

		inline const Storage<Point> &nodes() const
		{
			return nodes_;
		}

		inline void generate_global_element_ids()
		{
			Integer ne = n_elements();
			Integer offset = 0;

			comm_.exscan(&ne, &offset, 1, MPISum());

			for(Integer i = 0; i < ne; ++i) {
				elem(i).global_idx = i + offset;
			}
		}

	private:
		Communicator comm_;
		Storage<Elem>  elements_;
		Storage<Point> nodes_;
	};

	template<typename T, int Dim, int CoDim>
	inline void make(const Mesh<T, CoDim> &mesh, const typename Mesh<T, CoDim>::Elem &e, std::shared_ptr<Elem<T, Dim, CoDim>> &elem)
	{
		e.make_element(mesh.nodes(), elem);
	}

	template<typename T, int Dim, int CoDim>
	inline void make(const FunctionSpace<Mesh<T, CoDim>> &space, const typename Mesh<T, CoDim>::Elem &e, std::shared_ptr<Elem<T, Dim, CoDim>> &elem)
	{
		e.make_element(space.mesh().nodes(), elem);
	}

}

#endif //MOONOLITH_MESH_HPP
