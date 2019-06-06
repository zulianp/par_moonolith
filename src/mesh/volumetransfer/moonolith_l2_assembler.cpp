#include "moonolith_l2_assembler.hpp"
#include "moonolith_elem_triangle.hpp"

namespace moonolith {
    template class BuildQuadratureAffine<double, 1, 1, 1>;
    template class BuildQuadratureAffine<double, 2, 2, 2>;
    template class BuildQuadratureAffine<double, 3, 3, 3>;
    template class BuildQuadratureAffine<double, 3, 3, 2>;
    template class BuildQuadratureAffine<double, 2, 2, 1>;


    template class L2Transfer<Triangle<double, 2>, Triangle<double, 2>>;
}
