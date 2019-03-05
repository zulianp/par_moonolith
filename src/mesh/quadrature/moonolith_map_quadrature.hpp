#ifndef MOONOLITH_MAP_QUADRATURE_HPP
#define MOONOLITH_MAP_QUADRATURE_HPP

#include "moonolith_vector.hpp"
#include "moonolith_polyhedron.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_expanding_array.hpp"

namespace moonolith {

	template<typename T, int Dim>
	class Quadrature {
	public:
		using Point = moonolith::Vector<T, Dim>;

		Storage<Point> points;
		Storage<T>	   weights;
	};

	template<typename T>
	using Quadrature1 = moonolith::Quadrature<T, 1>;

	template<typename T>
	using Quadrature2 = moonolith::Quadrature<T, 2>;

	template<typename T>
	using Quadrature3 = moonolith::Quadrature<T, 3>;

	template<typename T>
	void map(
		const Quadrature3<T> &ref,
		const T &scale,
		const Polyhedron<T> &poly,
		Quadrature3<T> &out
	);

	template<int DimRef, int Dim, typename T>
	void map(
		const Quadrature<T, DimRef> &ref,
		const T &scale,
		const Polygon<T, Dim> &poly,
		Quadrature<T, Dim> &out
	);
}

#endif //MOONOLITH_MAP_QUADRATURE_HPP
