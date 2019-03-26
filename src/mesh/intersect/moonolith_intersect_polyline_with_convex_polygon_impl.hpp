#ifndef MOONOLITH_INTERSECT_POLYLINE_WITH_CONVEX_POLYGON_IMPL_HPP
#define MOONOLITH_INTERSECT_POLYLINE_WITH_CONVEX_POLYGON_IMPL_HPP

#include "moonolith_intersect_polyline_with_convex_polygon.hpp"


namespace moonolith {

	template<typename T>
	bool IntersectPolylineWithConvexPolygon2<T>::apply(const Storage<Point2> &polyline, const Polygon2 &polygon, Storage<Point2> &result, const T &tol) 
	{
		const auto n_line_nodes = polyline.size();
		const auto n_poly_nodes = polygon.size();
		//copy content
		input_buffer = polyline;
		result.clear();

		auto input  = &input_buffer;
		auto output = &result;

		side_num_ = -1;

		for(std::size_t i = 0; i < n_poly_nodes; ++i) {
			std::size_t ip1 = (i+1 == n_poly_nodes)? 0 : i + 1; 
			const auto &e1 = polygon[i];
			const auto &e2 = polygon[ip1];

			const std::size_t n_input_points = input->size();
			std::size_t n_outside = 0;

			is_inside.resize(n_input_points);
			output->clear();
			
			for(std::size_t j = 0; j < n_input_points; ++j) {
				const auto &p = (*input)[j];
				is_inside[j] = inside_half_plane(e1, e2, p, tol);
				n_outside += is_inside[j] == OUTSIDE;
			}

			if(n_input_points - n_outside == 0) return false;

			for(std::size_t j = 0; j < n_input_points - 1; ++j) {
				const auto jp1 = j + 1;

				const auto &s = (*input)[j];
				const auto &e = (*input)[jp1];

				if(is_inside[j]) {
					output->push_back(s);
					if( ( is_inside[j] != ON_EDGE ) && ( !is_inside[jp1] ) ) {
						output->push_back(intersect_lines(e1, e2, s, e));
					}
				} else if(is_inside[jp1]) {
					output->push_back(intersect_lines(e1, e2, s, e));
				} else if(is_inside[j] == ON_EDGE && is_inside[jp1] == ON_EDGE) {
					output->push_back(s);
					output->push_back(e);

					side_num_ = i;
				}
			}

			const auto n_output_points = output->size();

			if(n_output_points < 2) {
				return false;
			}

			n_output_points = isect_convex_polygon.remove_duplicate_points(*output, tol);

			if(n_output_points < 2) {
				return false;
			}
		}

		if(output != &result) {
			std::swap(*output, result);
		}

		return result.size() >= 2;
	}

	template<typename T>
	short IntersectPolylineWithConvexPolygon2<T>::inside_half_plane(const Point2 e1, const Point2 e2, const Point2 point, const T tol)
	{
		u = e1 - e2;
		v = point - e2;

		const auto dist = (u.x * v.y) - (v.x * u.y);

		if(dist < -tol) {
			return INSIDE;
		}

		if(dist > tol) {
			return OUTSIDE;
		}

		return ON_EDGE;
	}

}

#endif //MOONOLITH_INTERSECT_POLYLINE_WITH_CONVEX_POLYGON_HPP