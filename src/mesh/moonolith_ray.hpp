#ifndef MOONOLITH_RAY_HPP
#define MOONOLITH_RAY_HPP

#include "moonolith_vector.hpp"

namespace moonolith {

	template<typename T, int Dim>
	class Ray {
	public:
		Vector<T, Dim> o, dir;
	};

	template<typename T, int Dim>
	class Shape {
	public:
		virtual ~Shape() {}

		virtual bool intersect(
			const Ray<T, Dim> &ray,
			T &t) = 0;
	};

}

#endif //MOONOLITH_RAY_HPP
