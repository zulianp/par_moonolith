#ifndef MOONOLITH_TRIANGULATE_HPP
#define MOONOLITH_TRIANGULATE_HPP

#include "moonolith_polygon.hpp"

namespace moonolith {

	template<typename T>
	class TriangulatePolygon {
	public:
		void apply(const Polygon<T, 2> &in_polygon, Storage<int> &result);
	private:
		Storage<int> l, r;
	};

	template<typename T>
	void triangulate_polygon(const Polygon<T, 2> &p, Storage<int> &t)
	{
	    TriangulatePolygon<T>().apply(p, t);
	}
}

#endif //MOONOLITH_TRIANGULATE_HPP
