#ifndef MOONOLITH_BUILD_QUADRATURE_HPP
#define MOONOLITH_BUILD_QUADRATURE_HPP

#include "moonolith_intersect_polyline_with_convex_polygon.hpp"
#include "moonolith_map_quadrature.hpp"
#include "moonolith_line.hpp"
#include "moonolith_intersect_lines.hpp"


//FIXME
#include "moonolith_map_quadrature_impl.hpp"

namespace moonolith {

	template<class Shape1, class Shape2 = Shape1>
	class BuildQuadrature {};

	template<typename T, int Dim>
	class BuildQuadrature< Line<T, Dim> >{
	public:
		using Quadrature1 = moonolith::Quadrature<T, 1>;
		using Quadrature = moonolith::Quadrature<T, Dim>;
		using Line = moonolith::Line<T, Dim>;

		/// unscaled because test and trial roles are not defined yet
		bool apply(
			const Quadrature1 &ref,
			const Line &line1,
			const Line &line2,
			Quadrature &out)
		{
			if(!intersect_lines.apply(line1, line2, isect)) {
				return false;
			}

			// auto scale = to.length();
			map(ref, 1., isect, out);
			return true;
		}

	private:
		Line isect;
		IntersectLines<T, Dim> intersect_lines;
	};

	template<typename T>
	class BuildQuadrature< Polygon<T, 2> >  {
	public:
		using Polygon2    = moonolith::Polygon<T, 2>;
		using Quadrature2 = moonolith::Quadrature<T, 2>;

		bool apply(
			const Quadrature2 &ref,
			const Polygon2 &poly1,
			const Polygon2 &poly2,
			Quadrature2 &out)
		{
			if(!intersect_polygons.apply(poly1, poly2, isect)) {
				return false;
			}

			map(ref, 1., isect, out);
			return true;
		}

	private:
		Polygon2 isect;
		IntersectConvexPolygons<T, 2> intersect_polygons;
	};

}

#endif //MOONOLITH_BUILD_QUADRATURE_HPP
