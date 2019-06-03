#include "moonolith_elem_dual.hpp"

namespace moonolith {

    //P elements
    template class Dual<Segment<double, 1, 1>>;
    template class Dual<Segment<double, 1, 2>>;

    template class Dual<Triangle<double, 1, 2>>;
    template class Dual<Triangle<double, 1, 3>>;

    template class Dual<Tetrahedron<double, 1, 3>>;

    //Q elements
    template class Dual<Quad<double, 1, 2>>;
    template class Dual<Quad<double, 1, 3>>;

    template class Dual<Hexahedron<double, 1, 3>>;
}
