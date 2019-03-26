#ifndef MOONOLITH_DUPLICATE_INTERSECTION_AVOIDANCE_HPP
#define MOONOLITH_DUPLICATE_INTERSECTION_AVOIDANCE_HPP

#include "par_moonolith_config.hpp"
#include "moonolith_expanding_array.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_line.hpp"
#include "moonolith_dual_graph.hpp"
#include "moonolith_intersect_polyline_with_convex_polygon.hpp"

namespace moonolith {

	template<class MasterPoly, class SlavePoly>
	class DuplicateIntersectionAvoidance {};

	template<typename T, Integer Dim>
	class DuplicateIntersectionAvoidance<Polygon<T, Dim>, Line<T, Dim>> {
	public:
		using PolygonT = moonolith::Polygon<T, Dim>;
		using LineT    = moonolith::Line<T, Dim>;


		bool apply()
		{
			auto n = master_poly.size();

			isect.resize(n);
			intersected.resize(n);

			Integer n_intersected = 0;

			for(std::size_t i = 0; i < n; ++i) {
				bool yes = algo.apply(slave_poly, master_poly[i], isect[i]);
				intersected[i] = yes;
				n_intersected += yes;
			}

			if(n_intersected == 0) {
				return false;
			}

			if(n_intersected == 1) {
				return true;
			}

			//discover redundant intersections
			dual_graph.clear();

			bool found_adj = false;
			for(std::size_t i = 0; i < n; ++i) {
				if(!intersected[i]) continue;

				for(std::size_t j = 0; j < n; ++j) {
					if(!intersected[j]) continue;

					const bool added = dual_graph.template add_if_adj<T, Dim>(i, master_poly[i], j, master_poly[j]);

					if(added) {
						found_adj = added;
					}
				}
			}

			if(!found_adj) return true;



			///TODO
			return false;

		}


		//set these from outside then call apply
		Storage<PolygonT> master_poly;
		LineT slave_poly;

		//results will be stored here
		Storage<LineT> isect;
		Storage<bool>  intersected;


		IntersectPolylineWithConvexPolygon2<double> algo;

		DualGraph dual_graph;
	};

}

#endif //MOONOLITH_DUPLICATE_INTERSECTION_AVOIDANCE_HPP