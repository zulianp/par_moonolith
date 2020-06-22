#include "moonolith_l2_assembler_impl.hpp"
#include "moonolith_elem_triangle.hpp"
#include "moonolith_intersect_polyhedra_impl.hpp"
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
    template class BuildQuadratureAlgo<double, 1, 1, 1>;
    template class BuildQuadratureAlgo<double, 2, 2, 2>;
    template class BuildQuadratureAlgo<double, 3, 3, 3>;
    template class BuildQuadratureAlgo<double, 3, 3, 2>;
    template class BuildQuadratureAlgo<double, 2, 2, 1>;
    template class BuildQuadratureAlgo<double, 2, 3, 2>;

    ///Constant
    template class L2Transfer<Edge1<double>,    Edge1<double>>;
    template class L2Transfer<Tri1<double>,     Tri1<double>>;
    template class L2Transfer<Quad1<double>,    Quad1<double>>;
    template class L2Transfer<Tet1<double>,     Tet1<double>>;
    template class L2Transfer<Hex1<double>,     Hex1<double>>;

    ///First order
    template class L2Transfer<Edge2<double>,    Edge2<double>>;
    template class L2Transfer<Tri3<double>,     Tri3<double>>;
    template class L2Transfer<Quad4<double>,    Quad4<double>>;
    template class L2Transfer<Tet4<double>,     Tet4<double>>;
    template class L2Transfer<Hex8<double>,     Hex8<double>>;
    
    ///Second order
    template class L2Transfer<Edge3<double>,    Edge3<double>>;
    template class L2Transfer<Tri6<double>,     Tri6<double>>;
    template class L2Transfer<Quad8<double>,    Quad8<double>>;
    template class L2Transfer<Quad9<double>,    Quad9<double>>;
    template class L2Transfer<Tet10<double>,    Tet10<double>>;
    template class L2Transfer<Hex27<double>,    Hex27<double>>;
    
    //MIXED ORDER
    
    //Triangle
    template class L2Transfer<Tri6<double>,    Tri3<double>>;
    template class L2Transfer<Tri3<double>,    Tri6<double>>;
    template class L2Transfer<Tri6<double>,    Tri1<double>>;
    template class L2Transfer<Tri3<double>,    Tri1<double>>;

    template class L2Transfer<Tri1<double, 3>, Tri1<double, 3>>;
    template class L2Transfer<Tri3<double, 3>, Tri3<double, 3>>;
    template class L2Transfer<Tri6<double, 3>, Tri6<double, 3>>;

    //Quad
    template class L2Transfer<Quad8<double>,    Quad4<double>>;
    template class L2Transfer<Quad4<double>,    Quad8<double>>;
    template class L2Transfer<Quad8<double>,    Quad1<double>>;
    template class L2Transfer<Quad4<double>,    Quad1<double>>;

    //Tetrahedron
    template class L2Transfer<Tet10<double>,   Tet4<double>>;
    template class L2Transfer<Tet4<double>,    Tet10<double>>;
    template class L2Transfer<Tet10<double>,   Tet1<double>>;
    template class L2Transfer<Tet4<double>,    Tet1<double>>;

    //Hexahedron
    template class L2Transfer<Hex27<double>,   Hex8<double>>;
    // template class L2Transfer<Hex8<double>,    Hex27<double>>;
    template class L2Transfer<Hex27<double>,   Hex1<double>>;
    template class L2Transfer<Hex8<double>,    Hex1<double>>;

    //MIXED Geometry
    template class L2Transfer<Tri1<double>, Quad1<double>>;
    template class L2Transfer<Tri1<double>, Quad4<double>>;
    template class L2Transfer<Tri1<double>, Quad8<double>>;

    template class L2Transfer<Tri3<double>, Quad1<double>>;
    template class L2Transfer<Tri3<double>, Quad4<double>>;
    template class L2Transfer<Tri3<double>, Quad8<double>>;

    template class L2Transfer<Tri6<double>, Quad1<double>>;
    template class L2Transfer<Tri6<double>, Quad4<double>>;
    template class L2Transfer<Tri6<double>, Quad8<double>>;

    template class L2Transfer<Quad1<double>, Tri1<double>>;
    template class L2Transfer<Quad1<double>, Tri3<double>>;
    template class L2Transfer<Quad1<double>, Tri6<double>>;

    template class L2Transfer<Quad4<double>, Tri1<double>>;
    template class L2Transfer<Quad4<double>, Tri3<double>>;
    template class L2Transfer<Quad4<double>, Tri6<double>>;

    template class L2Transfer<Quad8<double>, Tri1<double>>;
    template class L2Transfer<Quad8<double>, Tri3<double>>;
    template class L2Transfer<Quad8<double>, Tri6<double>>;

    template class L2Transfer<Quad9<double>, Tri1<double>>;
    template class L2Transfer<Quad9<double>, Tri3<double>>;
    template class L2Transfer<Quad9<double>, Tri6<double>>;

    template class L2Transfer<Tet1<double>, Hex1<double>>;
    template class L2Transfer<Tet1<double>, Hex8<double>>;
    // template class L2Transfer<Tet1<double>, Hex27<double>>;

    template class L2Transfer<Tet4<double>, Hex1<double>>;
    template class L2Transfer<Tet4<double>, Hex8<double>>;
    // template class L2Transfer<Tet4<double>, Hex27<double>>;

    template class L2Transfer<Tet10<double>, Hex1<double>>;
    template class L2Transfer<Tet10<double>, Hex8<double>>;
    // template class L2Transfer<Tet10<double>, Hex27<double>>;

    template class L2Transfer<Hex1<double>, Tet1<double>>;
    template class L2Transfer<Hex1<double>, Tet4<double>>;
    template class L2Transfer<Hex1<double>, Tet10<double>>;

    template class L2Transfer<Hex8<double>, Tet1<double>>;
    template class L2Transfer<Hex8<double>, Tet4<double>>;
    template class L2Transfer<Hex8<double>, Tet10<double>>;

    template class L2Transfer<Hex27<double>, Tet1<double>>;
    template class L2Transfer<Hex27<double>, Tet4<double>>;
    template class L2Transfer<Hex27<double>, Tet10<double>>;

    //MIXED Dimensions
    template class L2Transfer<Tri1<double>, Edge1<double, 2>>;
    template class L2Transfer<Tri1<double>, Edge2<double, 2>>;
    template class L2Transfer<Tri1<double>, Edge3<double, 2>>;

    template class L2Transfer<Tri3<double>, Edge1<double, 2>>;
    template class L2Transfer<Tri3<double>, Edge2<double, 2>>;
    template class L2Transfer<Tri3<double>, Edge3<double, 2>>;

    template class L2Transfer<Tri6<double>, Edge1<double, 2>>;
    template class L2Transfer<Tri6<double>, Edge2<double, 2>>;
    template class L2Transfer<Tri6<double>, Edge3<double, 2>>;

    ////////////////////////////////////////////////////////////////////

    template class L2Transfer<Quad1<double>, Edge1<double, 2>>;
    template class L2Transfer<Quad1<double>, Edge2<double, 2>>;
    template class L2Transfer<Quad1<double>, Edge3<double, 2>>;

    template class L2Transfer<Quad4<double>, Edge1<double, 2>>;
    template class L2Transfer<Quad4<double>, Edge2<double, 2>>;
    template class L2Transfer<Quad4<double>, Edge3<double, 2>>;

    template class L2Transfer<Quad8<double>, Edge1<double, 2>>;
    template class L2Transfer<Quad8<double>, Edge2<double, 2>>;
    template class L2Transfer<Quad8<double>, Edge3<double, 2>>;

    ////////////////////////////////////////////////////////////////////
    template class L2Transfer<Tet1<double>, Tri1<double, 3>>;
    template class L2Transfer<Tet1<double>, Tri3<double, 3>>;
    template class L2Transfer<Tet1<double>, Tri6<double, 3>>;

    template class L2Transfer<Tet1<double>,  Quad1<double, 3>>;
    template class L2Transfer<Tet1<double>,  Quad4<double, 3>>;
    template class L2Transfer<Tet1<double>,  Quad8<double, 3>>;

    template class L2Transfer<Tet4<double>, Tri1<double, 3>>;
    template class L2Transfer<Tet4<double>, Tri3<double, 3>>;
    template class L2Transfer<Tet4<double>, Tri6<double, 3>>;

    template class L2Transfer<Tet4<double>,  Quad1<double, 3>>;
    template class L2Transfer<Tet4<double>,  Quad4<double, 3>>;
    template class L2Transfer<Tet4<double>,  Quad8<double, 3>>;

    template class L2Transfer<Tet10<double>, Tri1<double, 3>>;
    template class L2Transfer<Tet10<double>, Tri3<double, 3>>;
    template class L2Transfer<Tet10<double>, Tri6<double, 3>>;

    template class L2Transfer<Tet10<double>,  Quad1<double, 3>>;
    template class L2Transfer<Tet10<double>,  Quad4<double, 3>>;
    template class L2Transfer<Tet10<double>,  Quad8<double, 3>>;

    ////////////////////////////////////////////////////////////////////

    template class L2Transfer<Hex1<double>, Tri1<double, 3>>;
    template class L2Transfer<Hex1<double>, Tri3<double, 3>>;
    template class L2Transfer<Hex1<double>, Tri6<double, 3>>;

    template class L2Transfer<Hex1<double>,  Quad1<double, 3>>;
    template class L2Transfer<Hex1<double>,  Quad4<double, 3>>;
    template class L2Transfer<Hex1<double>,  Quad8<double, 3>>;

    template class L2Transfer<Hex8<double>, Tri1<double, 3>>;
    template class L2Transfer<Hex8<double>, Tri3<double, 3>>;
    template class L2Transfer<Hex8<double>, Tri6<double, 3>>;

    template class L2Transfer<Hex8<double>,  Quad1<double, 3>>;
    template class L2Transfer<Hex8<double>,  Quad4<double, 3>>;
    template class L2Transfer<Hex8<double>,  Quad8<double, 3>>;

    template class L2Transfer<Hex27<double>, Tri1<double, 3>>;
    template class L2Transfer<Hex27<double>, Tri3<double, 3>>;
    template class L2Transfer<Hex27<double>, Tri6<double, 3>>;

    template class L2Transfer<Hex27<double>,  Quad1<double, 3>>;
    template class L2Transfer<Hex27<double>,  Quad4<double, 3>>;
    template class L2Transfer<Hex27<double>,  Quad8<double, 3>>;

    ////////////////////////////////////////////////////////////////////

    ///Generic versions
    template class L2Transfer<Elem<double, 1, 1>, Elem<double, 1, 1>>;
    template class L2Transfer<Elem<double, 2, 2>, Elem<double, 2, 2>>;
    template class L2Transfer<Elem<double, 3, 3>, Elem<double, 3, 3>>;

    template class L2Transfer<Elem<double, 2, 2>, Elem<double, 1, 2>>;
    template class L2Transfer<Elem<double, 3, 3>, Elem<double, 2, 3>>;

    template class L2Transfer<Elem<double, 1, 2>, Elem<double, 1, 2>>;
    template class L2Transfer<Elem<double, 2, 3>, Elem<double, 2, 3>>;
}
