#ifndef MOONOLITH_POLYHEDRON_HPP
#define MOONOLITH_POLYHEDRON_HPP

#include "par_moonolith_config.hpp"
#include "opencl_adapter.hpp"

#include <vector>
#include <ostream>

namespace moonolith {

	template<typename T>
	T tetrahedron_volume(const Vector<T, 3> p1, const Vector<T, 3> p2, const Vector<T, 3> p3, const Vector<T, 3> p4);

	template<typename T, int Dim>
	class PMesh {
	public:
		using Vector = moonolith::Vector<T, Dim>;
		using Point  = moonolith::Vector<T, Dim>;

		//types
		const static int UNSTRUCTURED = 0;
		const static int AABB = 1;
		const static int TET = 2;
		const static int HEX = 3;
		const static int SURF = 4;
		const static int TRIANGLE = 5;
		const static int QUAD = 6;

		std::vector<Integer> el_ptr;
		std::vector<Integer> el_index;
		std::vector<Point> points;
		short type;

		inline void clear()
		{
			el_ptr.resize(1);
			el_ptr[0] = 0;
			el_index.clear();
			points.clear();
			type = UNSTRUCTURED;
		}

		inline std::size_t n_points() const
		{
			return points.size();
		}

		inline std::size_t n_elements() const
		{
			return el_ptr.size() - 1;
		}

		inline Point barycenter() const
		{
			Point ret;

			for(const auto &p : points) {
				ret += p;
			}

			ret /= points.size();
			return ret;
		}

		bool valid()
		{
			auto n = el_ptr.size();
			for(std::size_t i = 1; i < n; ++i) {
				bool ok = el_ptr[i] > el_ptr[i-1];
				assert(ok);
				if(!ok) {
					return false;
				}
			}

			std::vector<Vector> ns;
			normals(ns);

			for(const auto &n : ns) {
				auto n_norm = length(n);
				bool ok = std::abs(n_norm - 1.) < 1e-6;
				assert(ok);
				if(!ok) {
					return false;
				}

			}

			return true;
		}

		void describe(std::ostream &os) const
		{
			for(auto e : el_ptr) {
				os << e << " ";
			}

			os << "\n";

			for(auto i : el_index) {
				os << i << " ";
			}

			os << "\n";
		}

		void write_obj(std::ostream &os) const
		{
			const Integer n_elems = n_elements();
			const Integer n_nodes = n_points();

			os << "n_elements " << n_elems << " n_nodes " << n_nodes<< "\n";

			for(Integer i = 0; i < n_nodes; ++i) {
				const Integer offset = i * Dim;
				os << ("v");
				for(Integer d = 0; d < Dim; ++d) {
					os << " " << points[i][d];
				}

				os << ("\n");
			}

			for(Integer e = 0; e < n_elems; ++e) {
				const Integer begin = el_ptr[e];
				const Integer end 	= el_ptr[e + 1];

				os << ("f");
				for(Integer k = begin; k < end; ++k) {
					os << " " << ( el_index[k] + 1);
				}

				os << "\n";
			}

			os << "\n";
		}

		void normals(std::vector<Vector> &normals) const
		{
			auto bary = barycenter();		//FIXME TO REMOVE?

			auto n_elements = this->n_elements();

			normals.resize(n_elements);

			Vector u, v;
			for(std::size_t i = 0; i < n_elements; ++i) {
				const std::size_t begin = el_ptr[i];

				assert((el_ptr[i+1] - begin) >= Dim);//, "compute_normals: (end - begin) >= 3");

				const auto v_o = el_index[begin];
				const auto v_u = el_index[begin + 1];
				const auto v_v = el_index[begin + 2];

				const auto &o = points[v_o];
				u = points[v_u];
				v = points[v_v];

				u -= o;
				v -= o;

				auto &n = normals[i];
				n = cross(u, v);
				n = normalize(n);

				if(dot(n, u + o - bary) < 0) {
					n = -n;
				}

				assert(fabs(length(n) - 1.0) < 1e-6);
				assert( dot(n, u + o - bary) > 0);
			}
		}	

		void fix_ordering_and_get_normals(std::vector<Vector> &normals)
		{
			auto bary = barycenter();		//FIXME TO REMOVE?

			auto n_elements = this->n_elements();

			normals.resize(n_elements);

			Vector u, v;
			for(std::size_t i = 0; i < n_elements; ++i) {
				const std::size_t begin = el_ptr[i];

				assert((el_ptr[i+1] - begin) >= Dim);//, "compute_normals: (end - begin) >= 3");

				const auto v_o = el_index[begin];
				const auto v_u = el_index[begin + 1];
				const auto v_v = el_index[begin + 2];

				const auto &o = points[v_o];
				u = points[v_u];
				v = points[v_v];

				u -= o;
				v -= o;

				auto &n = normals[i];
				n = cross(u, v);
				n = normalize(n);

				if(dot(n, u + o - bary) < 0) {
					n = -n;

					if( (el_ptr[i + 1] - begin) == 4) {
						// generic_swap(Integer, el_index[begin + 0], el_index[begin + 3]);
						// generic_swap(Integer, el_index[begin + 1], el_index[begin + 2]);
					} else {
						std::swap(el_index[begin + 1], el_index[begin + 2]);
					}
				}

				assert(fabs(length(n) - 1.0) < 1e-6);
				assert( dot(n, u + o - bary) > 0);
			}
		}
	};

	template<typename T>
	using Polyhedron = PMesh<T, 3>;

	template<typename T>
	T volume(const Polyhedron<T> &polyhedron)
	{
		auto n_nodes = polyhedron.n_points();

		if(n_nodes == 4) {
			const auto &p = polyhedron.points;
			return fabs(tetrahedron_volume(p[0], p[1], p[2], p[3]));
		}

		auto b = polyhedron.barycenter();
		auto n_elements = polyhedron.n_elements();

		T result = 0.;
		for(auto i = 0; i < polyhedron.n_elements; ++i) {
			const auto begin = polyhedron.el_ptr[i];
			const auto end   = polyhedron.el_ptr[i + 1];

			const auto n_triangles = end - begin - 2;

			assert((end - begin) >= 3);

			const auto v1 = polyhedron.el_index[begin];
			const auto &p1 = polyhedron.points[v1];

			for(auto k = 1; k <= n_triangles; ++k) {
				const auto v2 = polyhedron.el_index[begin + k];
				const auto v3 = polyhedron.el_index[begin + k + 1];

				const auto &p2 = polyhedron.points[v2];
				const auto &p3 = polyhedron.points[v3];
				
				result += fabs(tetrahedron_volume(b, p1, p2, p3));
			}
		}

		return result;
	}
}

#endif //MOONOLITH_POLYHEDRON_HPP
