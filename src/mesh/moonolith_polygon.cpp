#include "moonolith_polygon_impl.hpp"

namespace moonolith {
	template class Polygon<double, 2>;
	template class Polygon<double, 3>;
	
	template class IntersectPolygons<double, 2>;
	template class IntersectConvexPolygons<double, 2>;
}