#ifndef MOONOLITH_PLANE_HPP
#define MOONOLITH_PLANE_HPP

#include "moonolith_vector.hpp"

namespace moonolith {
	
	template<typename T, int Dim>
	class Plane {
	public:
		using Point  = moonolith::Vector<T, Dim>;
		using Vector = moonolith::Vector<T, Dim>;

		inline T signed_dist(const Point &q) const
		{
			return dot(n, q - p);
		}

		Vector n;
		Point p;
	};
}

#endif //MOONOLITH_PLANE_HPP
