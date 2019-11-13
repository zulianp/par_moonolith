#include "moonolith_volume_surface_l2_assembler.hpp"
#include "moonolith_map_quadrature_impl.hpp"

#include "moonolith_elem.hpp"

namespace moonolith {
    template class VolumeSurfaceL2Assembler<Elem<double, 2, 2>, Elem<double, 1, 2>>;
    template class VolumeSurfaceL2Assembler<Elem<double, 3, 3>, Elem<double, 2, 3>>;

    template class BuildQuadratureWithDuplicateAvoidance<double, 2>;
    template class BuildQuadratureWithDuplicateAvoidance<double, 3>;
}
