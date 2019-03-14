#ifndef MOONOLITH_POLYGON_IMPL_HPP
#define MOONOLITH_POLYGON_IMPL_HPP

#include "moonolith_polygon.hpp"
#include "moonolith_make_unique.hpp"



#include <iostream>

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
	void Polygon<T, Dim>::reverse()
	{	
		using std::swap;

		const auto n_points = size();
		const auto half_n = n_points / 2;
		
		for(std::size_t i = 0; i < half_n; ++i) {
			const std::size_t i_inv = (n_points - 1 - i);
			swap((*this)[i], (*this)[i_inv]);
		}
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

}

#endif //MOONOLITH_POLYGON_IMPL_HPP
