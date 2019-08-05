#include "moonolith_elem_dual.hpp"

namespace moonolith {

    //P elements
    template class Dual<Edge2<double, 1>>;
    template class Dual<Edge2<double, 2>>;

    template class Dual<Tri3<double, 2>>;
    template class Dual<Tri3<double, 3>>;

    template class Dual<Tet4<double, 3>>;

    //Q elements
    template class Dual<Quad4<double, 2>>;
    template class Dual<Quad4<double, 3>>;

    template class Dual<Hex8<double, 3>>;
}
