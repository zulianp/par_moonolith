#ifndef MOONOLITH_POLYGON_IMPL_HPP
#define MOONOLITH_POLYGON_IMPL_HPP

#include "moonolith_polygon.hpp"

namespace moonolith {

	template<typename T>
	T trapezoid_area(const Vector<T, 2> &p1, const Vector<T, 2> &p2, const Vector<T, 2> &p3)
	{
		const auto d12 = p2 - p1;
		const auto d13 = p3 - p1;
		return (d12.x * d13.y - d13.x * d12.y);

	}
	
	template<typename T>
	T trapezoid_area(const Vector<T, 3> &p1, const Vector<T, 3> &p2, const Vector<T, 3> &p3)
	{
		const auto u = p2 - p1;
		const auto v = p3 - p1;
		return length(cross(u, v));
	}

	template<typename T, int Dim>
	typename Polygon<T, Dim>::Point Polygon<T, Dim>::barycenter() const
	{
		Point b;

		for(const auto &p : points) {
			b += p;
		}

		b /= points.size();
		return b;
	}

	template<typename T, int Dim>
	T Polygon<T, Dim>::area() const
	{

		std::size_t n_vertices = this->size();
		
		if(n_vertices == 3) {
			const auto &p1 = points[0];
			const auto &p2 = points[1];
			const auto &p3 = points[2];
			return 0.5*trapezoid_area(p1, p2, p3);
		}

		Point b = barycenter();
		Point pi;
		Point pip1;

		T result = 0;
		for(std::size_t i = 0; i < n_vertices; ++i) {
			auto ip1 = (i + 1 == n_vertices)? 0 : (i + 1);
			result += trapezoid_area(b, points[i], points[ip1]);
		}

		return 0.5*result;
	}

	template<typename T, int Dim>
	void IntersectConvexPolygon<T, Dim>::collapse_quasi_equal_points(Polygon &polygon, const T tol)
	{
		auto current_n_points = polygon.size();
		keep.resize(current_n_points);
		keep[0] = true;

		auto result_n_points = current_n_points;
		for(auto i = 1; i < current_n_points; ++i) {
			const auto im1 = i - 1;

			if( distance(polygon[i], polygon[im1]) <= tol ) {
				result_n_points--;
				keep[i] = false;
			} else {
				keep[i] = true;
			}
		}

		const auto last = (current_n_points - 1);;

		if(keep[last]) {
			if( distance( polygon[0], 
						  polygon[last] ) <= tol ) {
				
				result_n_points--;

				keep[last] = false;

			} else {
				keep[last] = true;
			}
		}

		auto range_to_fill_begin = -1;
		bool must_shift = false;

		for(auto i = 1; i < current_n_points; ++i) {
			if(keep[i] && must_shift) {
				assert(range_to_fill_begin > 0);
				
				const auto to   = range_to_fill_begin;
				const auto from = i;

				polygon[to] = polygon[from];
				
				keep[i] = false;
				
				if(keep[++range_to_fill_begin]) {
					range_to_fill_begin = -1;
					must_shift = false;
				}
			} 

			if(!keep[i] && !must_shift) {
				must_shift = true;
				range_to_fill_begin = i;
			}
		}

		polygon.resize(result_n_points);
	}

	template<typename T, int Dim>
	bool IntersectConvexPolygon<T, Dim>::apply(const Polygon &poly1, const Polygon &poly2, Polygon &result, const T &tol)
	{
		std::size_t n_vertices_1    = poly1.size();
		std::size_t n_input_points  = poly2.size();
		std::size_t n_output_points = 0;

		input_buffer = poly2;
		Polygon * input  = &input_buffer;
		Polygon * output = &result;

		for(std::size_t i = 0; i < n_vertices_1; ++i) {
			const auto ip1 = ((i + 1) == n_vertices_1) ? 0 : (i + 1);

			if(i > 0) {
				std::swap(input, output);

				n_input_points  = n_output_points;
				n_output_points = 0;
			}

			const auto &e1 = poly1.points[i];
			const auto &e2 = poly1.points[ip1];

			//lazy expand
			if(is_inside.size() < n_input_points) {
				is_inside.resize(n_input_points);
			}
			
			std::size_t n_outside = 0;
			for(std::size_t j = 0; j < n_input_points; ++j) {
				const auto &p = (*input)[j];

				is_inside[j] = inside_half_plane(e1, e2, p, tol);
				n_outside += is_inside[j] != INSIDE;	
			}

			if(n_input_points - n_outside == 0) return false;

			for(std::size_t j = 0; j < n_input_points; ++j) {
				const std::size_t jp1 = (j + 1 == n_input_points)? 0 : (j + 1);

				const auto &s = (*input)[j];
				const auto &e = (*input)[jp1];

				if(is_inside[j]) {
					if(n_output_points >= output->size()) {
						output->resize(n_output_points);
					}

					(*output)[n_output_points++] = s;


					if( ( is_inside[j] != ON_EDGE ) && ( !is_inside[jp1] ) ) {
						if(n_output_points >= output->size()) {
							output->resize(n_output_points);
						}

						(*output)[n_output_points++] = intersect_lines(e1, e2, s, e);
					}
				} else if(is_inside[jp1]) {

					if(n_output_points >= output->size()) {
						output->resize(n_output_points);
					}

					(*output)[n_output_points++] = intersect_lines(e1, e2, s, e);
				}
			}

			if(n_output_points < 3) {
				return false;
			}

			collapse_quasi_equal_points(*output, tol);

			if(output->size() < 3) {
				return false;
			}
		}

		if(output != &result) {
			result = *output;
		}

		return result.size() >= 3;
	}
}

#endif //MOONOLITH_POLYGON_IMPL_HPP
