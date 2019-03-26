#ifndef MOONOLITH_DUPLICATE_INTERSECTION_AVOIDANCE_HPP
#define MOONOLITH_DUPLICATE_INTERSECTION_AVOIDANCE_HPP

#include "par_moonolith_config.hpp"
#include "moonolith_expanding_array.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_line.hpp"
#include "moonolith_dual_graph.hpp"

namespace moonolith {

	template<class MasterPoly, class SlavePoly>
	class DuplicateIntersectionAvoidance {};

	template<typename T, Integer Dim>
	class DuplicateIntersectionAvoidance<Polygon<T, Dim>, Line<T, Dim>> {
	public:
		using PolygonT = moonolith::Polygon<T, Dim>;
		using LineT    = moonolith::Line<T, Dim>;

		Storage<PolygonT> master_poly;
		LineT slave_poly;
		Storage<LineT> isect;
	};

}

#endif //MOONOLITH_DUPLICATE_INTERSECTION_AVOIDANCE_HPP