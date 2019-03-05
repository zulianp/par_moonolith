#ifndef MOONOLITH_H_POLYTOPE_HPP
#define MOONOLITH_H_POLYTOPE_HPP

#include "moonolith_halfspace.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_polyhedron.hpp"
#include "moonolith_line.hpp"
#include "moonolith_expanding_array.hpp"

#include <vector>
#include <cassert>

namespace moonolith {

	template<typename T, int Dim>
	class HPolytope {
	public:
		using Vector = moonolith::Vector<T, Dim>;
		using HalfSpace = moonolith::HalfSpace<T, Dim>;
		Storage<HalfSpace> half_spaces;

		void make(const Polyhedron<T> &in)
		{
			Storage<Vector> normals;
			make(in, normals);
		}

		void make(const Polyhedron<T> &in, Storage<Vector> &normals) {
			auto n_sides = in.n_elements();

			half_spaces.resize(n_sides);
			in.normals(normals);

			for(std::size_t i = 0; i < n_sides; ++i) {
				const auto begin = in.el_ptr[i];
				assert(in.el_ptr[i + 1] - begin >= 3);
				
				half_spaces[i].n = normals[i];
				const auto v0 = in.el_index[begin];
				const auto &n = half_spaces[i].n;
				const auto &p = in.points[v0];

				half_spaces[i].d = dot(n, p);

				assert(std::abs(length(n) -1.) < 1e-6);
			}
		}

		void describe(std::ostream &os) const {

			for(const auto &h : half_spaces) {
				h.describe(os);
			}
		}
	};

}

#endif //MOONOLITH_H_POLYTOPE_HPP
