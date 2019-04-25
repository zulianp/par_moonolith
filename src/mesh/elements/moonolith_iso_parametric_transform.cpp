#include "moonolith_iso_parametric_transform.hpp"

#include "moonolith_elem_triangle.hpp"

namespace moonolith {
    template class IsoParametricTransform<Triangle<double, 1, 2>>;
    template class IsoParametricTransform<Triangle<double, 1, 3>>;
}