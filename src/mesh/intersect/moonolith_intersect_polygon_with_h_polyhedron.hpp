#ifndef MOONOLITH_INTERSECT_POLYGON_WITH_H_POLYHEDRON_HPP
#define MOONOLITH_INTERSECT_POLYGON_WITH_H_POLYHEDRON_HPP

#include "moonolith_polygon.hpp"
#include "moonolith_polyhedron.hpp"
#include "moonolith_h_polytope.hpp"
#include "moonolith_line.hpp"
#include "moonolith_intersect_halfspace.hpp"
#include "moonolith_intersect_polygons.hpp"

namespace moonolith {

	template<typename T>
	class IntersectPolygonWithHPolyhedron {
	public:

		using Polygon3 = moonolith::Polygon<T, 3>;
		using Vector   = typename Polygon3::Vector;
		using HPolyhedron = moonolith::HPolytope<T, 3>;
		using Line3    = moonolith::Line<T, 3>;
		using IntersectLineWithHalfSpace = moonolith::IntersectLineWithHalfSpace<T, 3>;

		short apply(const Polygon3 &polygon, const HPolyhedron &h_poly, Polygon3 &result, T tol = 1e-10);

	private:
		Line3 line, isect_line;
		Polygon3 in;

		IntersectLineWithHalfSpace isect_line_with_half_space;
		IntersectConvexPolygons<T, 3> intersect_polygons;
	};


}

#endif //MOONOLITH_INTERSECT_POLYGON_WITH_H_POLYHEDRON_HPP
