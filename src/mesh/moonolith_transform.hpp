#ifndef MOONOLITH_TRANSFORM_HPP
#define MOONOLITH_TRANSFORM_HPP

#include "moonolith_expanding_array.hpp"
#include "moonolith_vector.hpp"

#include <array>

namespace moonolith {
	
	template<typename T, int Dim>
	class Transform {
	public:
		using Vector = moonolith::Vector<T, Dim>;
		using Point = moonolith::Vector<T, Dim>;

		virtual ~Transform() {}

		virtual bool apply(const Point &in, Point &out) const = 0;
		virtual bool apply_inverse(const Point &in, Point &out) const = 0;
	};

}

#endif //MOONOLITH_TRANSFORM_HPP
