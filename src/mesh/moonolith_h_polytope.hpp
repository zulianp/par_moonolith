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

	template<typename T>
	class IntersectPolygon3WithHPolyhedron {
	public:
		using Polygon3 = moonolith::Polygon<T, 3>;
		using HPolyhedron = moonolith::HPolytope<T, 3>;
		using Line3 = moonolith::Line<T, 3>;

	private:
		using ISectLineHS = moonolith::IntersectLineWithHalfSpace<T, 3>;

		bool apply(const Polygon3 &polygon, const HPolyhedron &h_poly, Polygon3 &result, const T &tol = 1e-10)
		{
			const std::size_t n_half_spaces = h_poly.half_spaces.size();
			in = polygon;

			for(std::size_t k = 0; k < n_half_spaces; ++k) {
				const std::size_t n_points = in.points.size();
				result.clear();

				for(std::size_t i = 0; i < n_points; ++i) {
					const auto ip1 = (i + 1 == n_points) ? 0 : (i+1);

					line.p0 = in.points[i];
					line.p1 = in.points[ip1];

					int n_intersected = 0;
					bool line_outside_h_poly = false;
					bool aligned_with_separating_plane = false;

					bool orginal_vertex[2] = { true, true };

					auto ret = intersect_line_with_half_space.apply(line, h_poly.half_spaces[k], isect_line, tol);
					
					switch(ret) {
						case ISectLineHS::NO_INTERSECTION: {
							//outside half-space
							line_outside_h_poly = true;
							break;
						}
						case ISectLineHS::SEGMENT_FROM_POINT_0: 
						{
							orginal_vertex[1] = false;
							line = isect_line;
							++n_intersected;
							break;
						}
						case ISectLineHS::SEGMENT_FROM_POINT_1:
						{
							//intersection with separating plane
							orginal_vertex[0] = false;
							line = isect_line;
							++n_intersected;
							break;
						}

						case ISectLineHS::INSIDE: {
							//completely inside
							// line3 = isect_line; //they are the same
							break;
						}

						case ISectLineHS::ON_BOUNDARY: {
							aligned_with_separating_plane = true;
							break;
						}
					}

					
					if(line_outside_h_poly) {
						//the segment is to be skipped and not to be used
						continue;
					}

					result.points.push_back(isect_line.p0);

					if(n_intersected && !orginal_vertex[1]) {
						result.points.push_back(isect_line.p1);
					}
				}

				result.remove_duplicate_points(tol);
				if(result.points.size() < 3) return false;

				in = result;
			}

			return (result.points.size() >= 3);
		}

	private:
		Line3 line, isect_line;
		Polygon3 in;
		ISectLineHS intersect_line_with_half_space;
	};

	template<typename T>
	class IntersectConvexPolyhedronWithHPolyhedron {
	public:
		using Polyhedron = moonolith::Polyhedron<T>;
		using HPolyhedron = moonolith::HPolytope<T, 3>;
		using Vector = typename HPolyhedron::Vector;
		using IsectPolyWithHSpace = moonolith::IntersectPolyhedronWithHalfSpace<T>;

		bool apply(const HPolyhedron &h_poly, Polyhedron &in_polyhedron, const T &tol = 1e-10)
		{
			auto n_half_spaces = h_poly.half_spaces.size();

			in_polyhedron.fix_ordering_and_get_normals(poly_normals);

			//handles
			auto in_ptr      = &in_polyhedron;
			auto out_ptr     = &isect_polyhedron;
			auto in_normals  = &poly_normals;
			auto out_normals = &isect_normals;

			// p_mesh_print(in_ptr);
			for(std::size_t j = 0; j < n_half_spaces; ++j) {

				switch(
					intersect_poly_with_halfspace.apply(
						h_poly.half_spaces[j],
						*in_ptr, *in_normals,
						*out_ptr, *out_normals,
						tol)
					) 
				{	
					case IsectPolyWithHSpace::CONTAINED_USE_ORIGINAL: 
					{ 
						break; 
					}
					case IsectPolyWithHSpace::INTERSECTED: 
					{
						std::swap(in_ptr, out_ptr);
						std::swap(in_normals, out_normals);
						break;
					}
					case IsectPolyWithHSpace::NOT_INTERSECTED: 
					{ 
						return false; 
					}
					default: { assert(false); break; }
				}
			}

			if(&in_polyhedron != in_ptr) {
				std::swap(in_polyhedron, isect_polyhedron);
				// std::swap(in_normals, isect_normals);
			}

			return in_polyhedron.n_elements() >= 4;
		}

		IsectPolyWithHSpace intersect_poly_with_halfspace;

		//storage
		Polyhedron isect_polyhedron;
		Storage<Vector> isect_normals;
		Storage<Vector> poly_normals;
	};


	template<typename T>
	class IntersectConvexPolyhedra {
	public:
		using Polyhedron = moonolith::Polyhedron<T>;
		using HPolyhedron = moonolith::HPolytope<T, 3>;
		using Vector = typename HPolyhedron::Vector;

		using ISectCPWithHP = IntersectConvexPolyhedronWithHPolyhedron<T>;

		inline bool apply(const Polyhedron &p1, const Polyhedron &p2, Polyhedron &out, const T tol = 1e-10)
		{
			h_poly.make(p2, normal_buff);
			out = p1;
			return isect_cp_with_cp.apply(h_poly, out);
		}

	private:

		ISectCPWithHP isect_cp_with_cp;
		HPolyhedron h_poly;
		Storage<Vector> normal_buff;
	};

	template<typename T>
	inline bool intersect_convex_polyhedra(const Polyhedron<T> &poly1, const Polyhedron<T> &poly2, Polyhedron<T> &result) {
		return IntersectConvexPolyhedra<T>().apply(poly1, poly2, result);
	}

}

#endif //MOONOLITH_H_POLYTOPE_HPP
