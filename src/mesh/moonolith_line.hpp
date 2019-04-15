#ifndef MOONOLITH_LINE_HPP
#define MOONOLITH_LINE_HPP

#include "moonolith_vector.hpp"
#include "moonolith_geo_algebra.hpp"

namespace moonolith {

	template<typename T, int Dim>
	class Line {
	public:
		using Point = moonolith::Vector<T, Dim>;

		inline bool contains(const Point &p, const T tol) const
		{
			auto u = p  - p0;
			auto v = p1 - p0;

			auto len_u = length(u);
			auto len_v = length(v);

			if(approxeq(len_u, 0., tol)) {
				return true;
			}

			u /= len_u;
			v /= len_v;

			if(!approxeq(dot(u, v), 1., tol)) {
				return false;
			}

			return len_u < len_v + tol;
		}

		Point p0;
		Point p1;
	};

	template<typename T, int Dim>
	T measure(const Line<T, Dim> &line)
	{
		return length(line.p1 - line.p0);
	}


	template<typename T, int Dim>
	T measure(const Storage<Vector<T, Dim>> &poly_line)
	{
		T ret = 0.;

		std::size_t n = poly_line.size();

		for(std::size_t i = 1; i < n; ++i) {
			ret += length(poly_line[i - 1] - poly_line[i]);
		}

		return ret;
	}

	template<typename T, int Dim>
	bool approxeq(const Line<T, Dim> &l, const Line<T, Dim> &r, const T tol)
	{
		if(length(l.p0 - r.p0) < tol) {
			return length(l.p1 - r.p1) < tol; 
		} else {
			if(length(l.p0 - r.p1) < tol) {
				return length(l.p1 - r.p0) < tol; 
			}
		}

		return false;
	}

}

#endif //MOONOLITH_LINE_HPP
