#include "moonolith_elem.hpp"
#include "moonolith_elem_triangle.hpp"
#include "moonolith_elem_segment.hpp"

namespace moonolith {
    ////////////////////////////////////
    //P1
    template class Segment<double, 1, 1>;
    template class Segment<double, 1, 2>;
    template class Segment<double, 1, 3>;

    template class Triangle<double, 1, 2>;
    template class Triangle<double, 1, 3>;

    ////////////////////////////////////
    //P2
    template class Triangle<double, 2, 2>;
    template class Triangle<double, 2, 3>;
}