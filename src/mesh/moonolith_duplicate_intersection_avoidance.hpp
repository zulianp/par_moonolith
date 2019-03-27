#ifndef MOONOLITH_DUPLICATE_INTERSECTION_AVOIDANCE_HPP
#define MOONOLITH_DUPLICATE_INTERSECTION_AVOIDANCE_HPP

#include "par_moonolith_config.hpp"
#include "moonolith_expanding_array.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_line.hpp"
#include "moonolith_dual_graph.hpp"
#include "moonolith_intersect_polyline_with_convex_polygon.hpp"
#include "moonolith_intersect_polygon_with_h_polyhedron.hpp"

namespace moonolith {


	template<typename T,
			 Integer Dim,
	         class VolumeElement,
			 class SurfaceElement,
			 class Algorithm>
	class DuplicateIntersectionAvoidanceAux {
	public:

		bool apply()
		{
			auto n = master_poly.size();

			isect.resize(n);
			intersected.resize(n);
			side_intersected.resize(n);

			Integer n_intersected = 0;

			bool has_side_isect = false;

			for(std::size_t i = 0; i < n; ++i) {
				const bool yes = algo.apply(slave_poly, master_poly[i], isect[i]);
				intersected[i] = yes;
				n_intersected += yes;
				side_intersected[i] = algo.side_num();
				has_side_isect = has_side_isect || algo.has_side_intersection();
			}

			if(n_intersected == 0) {
				return false;
			}

			if(n_intersected == 1 || !has_side_isect) {
				return true;
			}

			//discover redundant intersections
			dual_graph.clear();

			bool found_adj = false;
			for(std::size_t i = 0; i < n; ++i) {
				if(!intersected[i]) continue;

				for(std::size_t j = 0; j < n; ++j) {
					if(!intersected[j] || i == j) continue;

					auto side_i = side_intersected[i];
					auto side_j = side_intersected[j];

					if(side_i >= 0 && side_j >= 0) {	

						//remove when dealing with non-conforming meshes
						assert(
							approxeq(
								moonolith::measure(isect[i]),
								moonolith::measure(isect[j]),
								1e-6)
						);

						//check that side is actually the same geometrically
						if(dual_graph.sides_are_colplanar(master_poly[i], side_i, master_poly[j], side_j, 1e-8)) {
							//remove the shortest of the two intersections 
							if(moonolith::measure(isect[i]) < moonolith::measure(isect[j])) {
								intersected[i] = false;
							} else {
								intersected[j] = false;
							}

							// std::cout << "HERE" << std::endl;

							--n_intersected;

							assert(n_intersected > 0);
							return true;
						}

						continue;
					}

					if(side_i >= 0 || side_j >= 0)  
					{
						assert(false); //If this has to be handle we will handle it
					}
				}
			}

			if(!found_adj) return true;

			///TODO
			assert(false);
			return false;
		}

		//set these from outside then call apply
		Storage<VolumeElement> master_poly;
		SurfaceElement slave_poly;

		//results will be stored here
		Storage<SurfaceElement> isect;
		Storage<bool>  intersected;

	private:
		Storage<Integer> side_intersected;
		Algorithm algo;
		DualGraph<T, Dim> dual_graph;
	};
	
	template<class MasterPoly, class SlavePoly>
	class DuplicateIntersectionAvoidance {};

	template<typename T, Integer Dim>
	class DuplicateIntersectionAvoidance<Polygon<T, Dim>, Line<T, Dim>> 
	: public DuplicateIntersectionAvoidanceAux<T, Dim, Polygon<T, Dim>, Line<T, Dim>, IntersectPolylineWithConvexPolygon2<T> > {};

	template<typename T>
	class DuplicateIntersectionAvoidance<Polyhedron<T>, Polygon<T, 3>> 
	: public DuplicateIntersectionAvoidanceAux<T, 3, Polyhedron<T>, Polygon<T, 3>, IntersectPolygonWithHPolyhedron<T> > {};

}

#endif //MOONOLITH_DUPLICATE_INTERSECTION_AVOIDANCE_HPP