#include "moonolith_l2_assembler_impl.hpp"
#include "moonolith_elem_triangle.hpp"

namespace moonolith {
    template class BuildQuadratureAlgo<double, 1, 1, 1>;
    template class BuildQuadratureAlgo<double, 2, 2, 2>;
    template class BuildQuadratureAlgo<double, 3, 3, 3>;
    template class BuildQuadratureAlgo<double, 3, 3, 2>;
    template class BuildQuadratureAlgo<double, 2, 2, 1>;
    template class BuildQuadratureAlgo<double, 2, 3, 2>;

    ///Constant
    template class L2Transfer<Segment<double, 0>,     Segment<double, 0>>;
    template class L2Transfer<Triangle<double, 0>,    Triangle<double, 0>>;
    template class L2Transfer<Quad<double, 0>,        Quad<double, 0>>;
    template class L2Transfer<Tetrahedron<double, 0>, Tetrahedron<double, 0>>;
    template class L2Transfer<Hexahedron<double, 0>,  Hexahedron<double, 0>>;

    ///First order
    template class L2Transfer<Segment<double, 1>,     Segment<double, 1>>;
    template class L2Transfer<Triangle<double, 1>,    Triangle<double, 1>>;
    template class L2Transfer<Quad<double, 1>,        Quad<double, 1>>;
    template class L2Transfer<Tetrahedron<double, 1>, Tetrahedron<double, 1>>;
    template class L2Transfer<Hexahedron<double, 1>,  Hexahedron<double, 1>>;
    
    ///Second order
    template class L2Transfer<Segment<double, 2>,     Segment<double, 2>>;
    template class L2Transfer<Triangle<double, 2>,    Triangle<double, 2>>;
    template class L2Transfer<Quad<double, 2>,        Quad<double, 2>>;
    template class L2Transfer<Tetrahedron<double, 2>, Tetrahedron<double, 2>>;
    // template class L2Transfer<Hexahedron<double, 2>, Hexahedron<double, 2>>;
    
    //MIXED ORDER
    
    //Triangle
    template class L2Transfer<Triangle<double, 2>,    Triangle<double, 1>>;
    template class L2Transfer<Triangle<double, 1>,    Triangle<double, 2>>;
    template class L2Transfer<Triangle<double, 2>,    Triangle<double, 0>>;
    template class L2Transfer<Triangle<double, 1>,    Triangle<double, 0>>;

    template class L2Transfer<Triangle<double, 0, 3>, Triangle<double, 0, 3>>;
    template class L2Transfer<Triangle<double, 1, 3>, Triangle<double, 1, 3>>;
    template class L2Transfer<Triangle<double, 2, 3>, Triangle<double, 2, 3>>;

    //Quad
    template class L2Transfer<Quad<double, 2>,    Quad<double, 1>>;
    template class L2Transfer<Quad<double, 1>,    Quad<double, 2>>;
    template class L2Transfer<Quad<double, 2>,    Quad<double, 0>>;
    template class L2Transfer<Quad<double, 1>,    Quad<double, 0>>;

    //Tetrahedron
    template class L2Transfer<Tetrahedron<double, 2>,    Tetrahedron<double, 1>>;
    template class L2Transfer<Tetrahedron<double, 1>,    Tetrahedron<double, 2>>;
    template class L2Transfer<Tetrahedron<double, 2>,    Tetrahedron<double, 0>>;
    template class L2Transfer<Tetrahedron<double, 1>,    Tetrahedron<double, 0>>;

    //Hexahedron
    template class L2Transfer<Hexahedron<double, 2>,    Hexahedron<double, 1>>;
    // template class L2Transfer<Hexahedron<double, 1>,    Hexahedron<double, 2>>;
    template class L2Transfer<Hexahedron<double, 2>,    Hexahedron<double, 0>>;
    template class L2Transfer<Hexahedron<double, 1>,    Hexahedron<double, 0>>;

    //MIXED Geometry
    template class L2Transfer<Triangle<double, 0>, Quad<double, 0>>;
    template class L2Transfer<Triangle<double, 0>, Quad<double, 1>>;
    template class L2Transfer<Triangle<double, 0>, Quad<double, 2>>;

    template class L2Transfer<Triangle<double, 1>, Quad<double, 0>>;
    template class L2Transfer<Triangle<double, 1>, Quad<double, 1>>;
    template class L2Transfer<Triangle<double, 1>, Quad<double, 2>>;

    template class L2Transfer<Triangle<double, 2>, Quad<double, 0>>;
    template class L2Transfer<Triangle<double, 2>, Quad<double, 1>>;
    template class L2Transfer<Triangle<double, 2>, Quad<double, 2>>;

    template class L2Transfer<Quad<double, 0>, Triangle<double, 0>>;
    template class L2Transfer<Quad<double, 0>, Triangle<double, 1>>;
    template class L2Transfer<Quad<double, 0>, Triangle<double, 2>>;

    template class L2Transfer<Quad<double, 1>, Triangle<double, 0>>;
    template class L2Transfer<Quad<double, 1>, Triangle<double, 1>>;
    template class L2Transfer<Quad<double, 1>, Triangle<double, 2>>;

    template class L2Transfer<Quad<double, 2>, Triangle<double, 0>>;
    template class L2Transfer<Quad<double, 2>, Triangle<double, 1>>;
    template class L2Transfer<Quad<double, 2>, Triangle<double, 2>>;

    template class L2Transfer<Tetrahedron<double, 0>, Hexahedron<double, 0>>;
    template class L2Transfer<Tetrahedron<double, 0>, Hexahedron<double, 1>>;
    // template class L2Transfer<Tetrahedron<double, 0>, Hexahedron<double, 2>>;

    template class L2Transfer<Tetrahedron<double, 1>, Hexahedron<double, 0>>;
    template class L2Transfer<Tetrahedron<double, 1>, Hexahedron<double, 1>>;
    // template class L2Transfer<Tetrahedron<double, 1>, Hexahedron<double, 2>>;

    template class L2Transfer<Tetrahedron<double, 2>, Hexahedron<double, 0>>;
    template class L2Transfer<Tetrahedron<double, 2>, Hexahedron<double, 1>>;
    // template class L2Transfer<Tetrahedron<double, 2>, Hexahedron<double, 2>>;

    template class L2Transfer<Hexahedron<double, 0>, Tetrahedron<double, 0>>;
    template class L2Transfer<Hexahedron<double, 0>, Tetrahedron<double, 1>>;
    template class L2Transfer<Hexahedron<double, 0>, Tetrahedron<double, 2>>;

    template class L2Transfer<Hexahedron<double, 1>, Tetrahedron<double, 0>>;
    template class L2Transfer<Hexahedron<double, 1>, Tetrahedron<double, 1>>;
    template class L2Transfer<Hexahedron<double, 1>, Tetrahedron<double, 2>>;

    template class L2Transfer<Hexahedron<double, 2>, Tetrahedron<double, 0>>;
    template class L2Transfer<Hexahedron<double, 2>, Tetrahedron<double, 1>>;
    template class L2Transfer<Hexahedron<double, 2>, Tetrahedron<double, 2>>;

    //MIXED Dimensions
    template class L2Transfer<Triangle<double, 0>, Segment<double, 0, 2>>;
    template class L2Transfer<Triangle<double, 0>, Segment<double, 1, 2>>;
    template class L2Transfer<Triangle<double, 0>, Segment<double, 2, 2>>;

    template class L2Transfer<Triangle<double, 1>, Segment<double, 0, 2>>;
    template class L2Transfer<Triangle<double, 1>, Segment<double, 1, 2>>;
    template class L2Transfer<Triangle<double, 1>, Segment<double, 2, 2>>;

    template class L2Transfer<Triangle<double, 2>, Segment<double, 0, 2>>;
    template class L2Transfer<Triangle<double, 2>, Segment<double, 1, 2>>;
    template class L2Transfer<Triangle<double, 2>, Segment<double, 2, 2>>;

    ////////////////////////////////////////////////////////////////////

    template class L2Transfer<Quad<double, 0>, Segment<double, 0, 2>>;
    template class L2Transfer<Quad<double, 0>, Segment<double, 1, 2>>;
    template class L2Transfer<Quad<double, 0>, Segment<double, 2, 2>>;

    template class L2Transfer<Quad<double, 1>, Segment<double, 0, 2>>;
    template class L2Transfer<Quad<double, 1>, Segment<double, 1, 2>>;
    template class L2Transfer<Quad<double, 1>, Segment<double, 2, 2>>;

    template class L2Transfer<Quad<double, 2>, Segment<double, 0, 2>>;
    template class L2Transfer<Quad<double, 2>, Segment<double, 1, 2>>;
    template class L2Transfer<Quad<double, 2>, Segment<double, 2, 2>>;

    ////////////////////////////////////////////////////////////////////
    template class L2Transfer<Tetrahedron<double, 0>, Triangle<double, 0, 3>>;
    template class L2Transfer<Tetrahedron<double, 0>, Triangle<double, 1, 3>>;
    template class L2Transfer<Tetrahedron<double, 0>, Triangle<double, 2, 3>>;

    template class L2Transfer<Tetrahedron<double, 0>,  Quad<double, 0, 3>>;
    template class L2Transfer<Tetrahedron<double, 0>,  Quad<double, 1, 3>>;
    template class L2Transfer<Tetrahedron<double, 0>,  Quad<double, 2, 3>>;

    template class L2Transfer<Tetrahedron<double, 1>, Triangle<double, 0, 3>>;
    template class L2Transfer<Tetrahedron<double, 1>, Triangle<double, 1, 3>>;
    template class L2Transfer<Tetrahedron<double, 1>, Triangle<double, 2, 3>>;

    template class L2Transfer<Tetrahedron<double, 1>,  Quad<double, 0, 3>>;
    template class L2Transfer<Tetrahedron<double, 1>,  Quad<double, 1, 3>>;
    template class L2Transfer<Tetrahedron<double, 1>,  Quad<double, 2, 3>>;

    template class L2Transfer<Tetrahedron<double, 2>, Triangle<double, 0, 3>>;
    template class L2Transfer<Tetrahedron<double, 2>, Triangle<double, 1, 3>>;
    template class L2Transfer<Tetrahedron<double, 2>, Triangle<double, 2, 3>>;

    template class L2Transfer<Tetrahedron<double, 2>,  Quad<double, 0, 3>>;
    template class L2Transfer<Tetrahedron<double, 2>,  Quad<double, 1, 3>>;
    template class L2Transfer<Tetrahedron<double, 2>,  Quad<double, 2, 3>>;

    ////////////////////////////////////////////////////////////////////

    template class L2Transfer<Hexahedron<double, 0>, Triangle<double, 0, 3>>;
    template class L2Transfer<Hexahedron<double, 0>, Triangle<double, 1, 3>>;
    template class L2Transfer<Hexahedron<double, 0>, Triangle<double, 2, 3>>;

    template class L2Transfer<Hexahedron<double, 0>,  Quad<double, 0, 3>>;
    template class L2Transfer<Hexahedron<double, 0>,  Quad<double, 1, 3>>;
    template class L2Transfer<Hexahedron<double, 0>,  Quad<double, 2, 3>>;

    template class L2Transfer<Hexahedron<double, 1>, Triangle<double, 0, 3>>;
    template class L2Transfer<Hexahedron<double, 1>, Triangle<double, 1, 3>>;
    template class L2Transfer<Hexahedron<double, 1>, Triangle<double, 2, 3>>;

    template class L2Transfer<Hexahedron<double, 1>,  Quad<double, 0, 3>>;
    template class L2Transfer<Hexahedron<double, 1>,  Quad<double, 1, 3>>;
    template class L2Transfer<Hexahedron<double, 1>,  Quad<double, 2, 3>>;

    template class L2Transfer<Hexahedron<double, 2>, Triangle<double, 0, 3>>;
    template class L2Transfer<Hexahedron<double, 2>, Triangle<double, 1, 3>>;
    template class L2Transfer<Hexahedron<double, 2>, Triangle<double, 2, 3>>;

    template class L2Transfer<Hexahedron<double, 2>,  Quad<double, 0, 3>>;
    template class L2Transfer<Hexahedron<double, 2>,  Quad<double, 1, 3>>;
    template class L2Transfer<Hexahedron<double, 2>,  Quad<double, 2, 3>>;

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
