#include "moonolith_elem.hpp"

#include "moonolith_elem_segment.hpp"
#include "moonolith_elem_triangle.hpp"
#include "moonolith_elem_tetrahedron.hpp"

#include "moonolith_elem_quad.hpp"
#include "moonolith_elem_hexahedron.hpp"

namespace moonolith {
    ////////////////////////////////////
    //P1
    template class Segment<double, 1, 1>;
    template class Segment<double, 1, 2>;
    template class Segment<double, 1, 3>;

    template class Triangle<double, 1, 2>;
    template class Triangle<double, 1, 3>;

    template class Tetrahedron<double, 1, 3>;
    ////////////////////////////////////
    //P2
    template class Triangle<double, 2, 2>;
    template class Triangle<double, 2, 3>;
    ////////////////////////////////////


    ////////////////////////////////////
    //Q1
    template class Quad<double, 1, 2>;
    template class Quad<double, 1, 3>;
    template class Hexahedron<double, 1, 3>;
}
