#ifndef MOONOLITH_PROJECT_CONVEX_POLYGONS_HPP
#define MOONOLITH_PROJECT_CONVEX_POLYGONS_HPP

#include "moonolith_plane.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_householder.hpp"
#include "moonolith_intersect_polygons.hpp"
#include "moonolith_triangulate.hpp"

namespace moonolith {
	template<typename T>
	class ProjectConvexPolygons {
	public:
		using Polygon2 = moonolith::Polygon<T, 2>;
		using Vector2  = typename Polygon2::Vector;

		using Polygon3 = moonolith::Polygon<T, 3>;
		using Vector3  = typename Polygon3::Vector;
		using Plane3   = moonolith::Plane<T, 3>;

		bool project_intersect_and_map_quadrature(
			const Polygon3 &poly1,
			const Polygon3 &poly2,
			const Plane3 &plane,
			//ref-quad-rule
			const Storage<Vector2> &q_points,
			const Storage<T> &q_weights,
			const T weight,
			Storage<Vector3>  &composite_q_points,
			Storage<T>        &composite_q_weights
		);
	};

}

#endif //MOONOLITH_PROJECT_CONVEX_POLYGONS_HPP
