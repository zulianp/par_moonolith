#include "moonolith_elem.hpp"

#include "moonolith_elem_segment.hpp"
#include "moonolith_elem_triangle.hpp"
#include "moonolith_elem_tetrahedron.hpp"

#include "moonolith_elem_quad.hpp"
#include "moonolith_elem_hexahedron.hpp"

#include "moonolith_elem_edge.hpp"
#include "moonolith_elem_edge1.hpp"
#include "moonolith_elem_edge2.hpp"
#include "moonolith_elem_edge3.hpp"

#include "moonolith_elem_tri.hpp"
#include "moonolith_elem_tri1.hpp"
#include "moonolith_elem_tri3.hpp"
#include "moonolith_elem_tri6.hpp"

#include "moonolith_elem_quad.hpp"
#include "moonolith_elem_quad1.hpp"
#include "moonolith_elem_quad4.hpp"
#include "moonolith_elem_quad8.hpp"
#include "moonolith_elem_quad9.hpp"

#include "moonolith_elem_tet.hpp"
#include "moonolith_elem_tet1.hpp"
#include "moonolith_elem_tet4.hpp"
#include "moonolith_elem_tet10.hpp"

#include "moonolith_elem_hex.hpp"
#include "moonolith_elem_hex1.hpp"
#include "moonolith_elem_hex8.hpp"
#include "moonolith_elem_hex27.hpp"

namespace moonolith {
    ////////////////////////////////////
    //P1
    // template class Segment<double, 1, 1>;
    // template class Segment<double, 1, 2>;
    // template class Segment<double, 1, 3>;

    // template class Triangle<double, 1, 2>;
    // template class Triangle<double, 1, 3>;

    // template class Tetrahedron<double, 1, 3>;
    // ////////////////////////////////////
    // //P2
    // template class Triangle<double, 2, 2>;
    // template class Triangle<double, 2, 3>;
    // ////////////////////////////////////


    // ////////////////////////////////////
    // //Q1
    // template class Quad<double, 1, 2>;
    // template class Quad<double, 1, 3>;
    // template class Hexahedron<double, 1, 3>;

    template class Edge1<double, 1>;
    template class Edge1<double, 2>;
    template class Edge1<double, 3>;

    template class Edge2<double, 1>;
    template class Edge2<double, 2>;
    template class Edge2<double, 3>;

    template class Edge3<double, 1>;
    template class Edge3<double, 2>;
    template class Edge3<double, 3>;


    template class Tri1<double, 2>;
    template class Tri1<double, 3>;

    template class Tri3<double, 2>;
    template class Tri3<double, 3>;


    template class Tri6<double, 2>;
    template class Tri6<double, 3>;

    template class Tet4<double, 3>;
    template class Tet10<double, 3>;

    template class Quad4<double, 2>;
    template class Quad4<double, 3>;

    template class Quad8<double, 2>;
    template class Quad8<double, 3>;

    template class Hex8<double, 3>;
    template class Hex27<double, 3>;
}
