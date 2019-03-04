#include "moonolith_polygon_impl.hpp"

namespace moonolith {
	template class Polygon<double, 2>;
	template class Polygon<double, 3>;
	
	template class IntersectPolygons<double, 2>;
	template class IntersectConvexPolygons<double, 2>;

	template bool sorted<double, Integer>(
		const std::vector<Vector<double, 3>> &points,
		const Vector<double, 3> &normal,
		Integer *index,
		const std::size_t n_points);
}