#include "moonolith_build_quadrature.hpp"
#include "moonolith_map_quadrature_impl.hpp"
#include "moonolith_intersect_polyhedra_impl.hpp"

#include "moonolith_intersect_polyhedra_impl.hpp"

namespace moonolith {

    template class BuildQuadrature<Polygon<double, 2>, Polygon<double, 2>>;
    template class BuildQuadrature<Polygon<double, 3>, Polygon<double, 3>>;
    template class BuildQuadrature<Polyhedron<double>, Polyhedron<double>>;
    template class BuildQuadrature<Line<double, 2>, Polygon<double, 2>>;
    template class BuildQuadrature<Polygon<double, 2>, Line<double, 2>>;
    template class BuildQuadrature<Polygon<double, 3>, Polyhedron<double>>;
    template class BuildQuadrature<Polyhedron<double>, Polygon<double, 3>>;
    template class BuildQuadrature<Polyhedron4<double>>;

}  // namespace moonolith
