#ifndef MOONOLITH_SHAPE_HPP
#define MOONOLITH_SHAPE_HPP

#include "moonolith_ray.hpp"

namespace moonolith {

	template<typename T, int Dim>
	class Shape {
	public:
		virtual ~Shape() {}

		virtual bool intersect(
			const Ray<T, Dim> &ray,
			T &t) = 0;
	};

}


#endif //MOONOLITH_SHAPE_HPP
