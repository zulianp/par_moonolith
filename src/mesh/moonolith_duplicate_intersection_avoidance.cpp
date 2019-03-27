#include "moonolith_duplicate_intersection_avoidance.hpp"

namespace moonolith {
	template class DuplicateIntersectionAvoidance<Polygon<double, 2>, Line<double, 2>>;
	template class DuplicateIntersectionAvoidance<Polyhedron<double>, Polygon<double, 3>>;
}
