#include "moonolith_l2_assembler.hpp"

namespace moonolith {
    template class BuildQuadratureAffine<double, 1, 1, 1>;
    template class BuildQuadratureAffine<double, 2, 2, 2>;
    template class BuildQuadratureAffine<double, 3, 3, 3>;
    template class BuildQuadratureAffine<double, 3, 3, 2>;
    template class BuildQuadratureAffine<double, 2, 2, 1>;
}
