#ifndef MOONOLITH_POLYGON_IMPL_HPP
#define MOONOLITH_POLYGON_IMPL_HPP

#include "moonolith_polygon.hpp"
#include "moonolith_make_unique.hpp"
#include "clipper/clipper.hpp"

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
	void IntersectConvexPolygons<T, Dim>::remove_duplicate_points(Polygon &polygon, const T tol)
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
	bool IntersectConvexPolygons<T, Dim>::apply(const Polygon &poly1, const Polygon &poly2, Polygon &result, const T &tol)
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

			const auto &e1 = poly1[i];
			const auto &e2 = poly1[ip1];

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

			remove_duplicate_points(*output, tol);

			if(output->size() < 3) {
				return false;
			}
		}

		if(output != &result) {
			result = *output;
		}

		return result.size() >= 3;
	}

	template<typename T, int Dim>
	class IntersectPolygons<T, Dim>::Impl {
	public:
		using Paths   = ClipperLib::Paths;
		using Clipper = ClipperLib::Clipper;

		using Polygon = moonolith::Polygon<T, Dim>;
		using Point   = typename Polygon::Point;

		Paths subj, clip, solution;
		Clipper c;

		inline bool apply(const Polygon &poly1, const Polygon &poly2, std::vector<Polygon> &result, const T &tol)
		{
			using namespace ClipperLib;

			auto n_vertices_1 = poly1.size();
			auto n_vertices_2 = poly2.size();

			T min_x = poly1[0].x;
			T min_y = poly1[0].y;
			T max_x = poly1[0].x;
			T max_y = poly1[0].y;

			for(int i = 1; i < n_vertices_1; ++i) {
			    min_x = std::min(min_x, poly1[i].x);
			    max_x = std::max(max_x, poly1[i].x);

			    min_y = std::min(min_y, poly1[i].y);
			    max_y = std::max(max_y, poly1[i].y);
			}

			for(int i = 1; i < n_vertices_2; ++i) {
			    min_x = std::min(min_x, poly2.points[i].x);
			    max_x = std::max(max_x, poly2.points[i].x);

			    min_y = std::min(min_y, poly2.points[i].y);
			    max_y = std::max(max_y, poly2.points[i].y);
			}

			const T denom = std::max(max_x - min_x, max_y - min_y);
			const T cut_off = std::min(1e16, 1e16/denom); //1e18 is the max represented value

			subj.resize(1), clip.resize(1);
			subj[0].reserve(n_vertices_1);
			clip[0].reserve(n_vertices_2);

			for(int i = 0; i < n_vertices_1; ++i) {
			    subj[0].push_back(
			        IntPoint(
			         (poly1[i].x - min_x) * cut_off,
			         (poly1[i].y - min_y) * cut_off)
			        );
			}

			for(int i = 0; i < n_vertices_2; ++i) {
			    clip[0].push_back(
			        IntPoint(
			         (poly2.points[i].x - min_x) * cut_off,
			         (poly2.points[i].y - min_y) * cut_off)
			        );
			}

			//perform intersection ...
			c.AddPaths(subj, ptSubject, true);
			c.AddPaths(clip, ptClip, true);
			c.Execute(ctIntersection, solution, pftNonZero, pftNonZero);

			if(solution.empty() || solution[0].size() < 3) return false;

			assert(solution.size() == 1);

			auto n_islands = solution.size();
			result.resize(n_islands);

			std::size_t n_actual_intersection = 0;

			for(std::size_t k = 0; k < n_islands; ++k) {
			    auto n_nodes = solution[k].size();
			    if(n_nodes < 3) {
			        continue;
			    }

			    result[n_actual_intersection].points.resize(n_nodes);
			    
			    for(std::size_t i = 0; i < n_nodes; ++i) {
			        result[n_actual_intersection].points[i].x = solution[k][i].X/cut_off + min_x;
			        result[n_actual_intersection].points[i].y = solution[k][i].Y/cut_off + min_y;
			    }

			    ++n_actual_intersection;
			}

			//clean-up
			subj.clear();
			clip.clear();
			solution.clear();
			c.Clear();

			if(n_actual_intersection == 0) {
			    result.clear();
			    return false;
			}

			result.resize(n_actual_intersection);
			return true;
		}

	};

	template<typename T, int Dim>
	IntersectPolygons<T, Dim>::IntersectPolygons()
	: impl_(moonolith::make_unique<Impl>())
	{ }

	template<typename T, int Dim>
	IntersectPolygons<T, Dim>::~IntersectPolygons()
	{ }

	template<typename T, int Dim>
	bool IntersectPolygons<T, Dim>::apply(const Polygon &poly1, const Polygon &poly2, std::vector<Polygon> &result, const T &tol)
	{
		return impl_->apply(poly1, poly2, result, tol);
	}

}

#endif //MOONOLITH_POLYGON_IMPL_HPP
