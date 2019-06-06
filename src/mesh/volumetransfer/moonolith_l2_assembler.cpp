#include "moonolith_l2_assembler.hpp"
#include "moonolith_elem_triangle.hpp"

namespace moonolith {
    template class BuildQuadratureAlgo<double, 1, 1, 1>;
    template class BuildQuadratureAlgo<double, 2, 2, 2>;
    template class BuildQuadratureAlgo<double, 3, 3, 3>;
    template class BuildQuadratureAlgo<double, 3, 3, 2>;
    template class BuildQuadratureAlgo<double, 2, 2, 1>;

    template class L2Transfer<Triangle<double, 1>,    Triangle<double, 1>>;
    template class L2Transfer<Quad<double, 1>,        Quad<double, 1>>;
    template class L2Transfer<Tetrahedron<double, 1>, Tetrahedron<double, 1>>;
   
    template class L2Transfer<Triangle<double, 2>,    Triangle<double, 2>>;
    template class L2Transfer<Quad<double, 2>,        Quad<double, 2>>;
    template class L2Transfer<Tetrahedron<double, 2>, Tetrahedron<double, 2>>;

    template class L2Transfer<Triangle<double, 1>,    Triangle<double, 2>>;
    template class L2Transfer<Tetrahedron<double, 1>, Tetrahedron<double, 2>>;

    template class L2Transfer<Triangle<double, 2>,    Triangle<double, 1>>;
    template class L2Transfer<Tetrahedron<double, 2>, Tetrahedron<double, 1>>;

    //FIXME This has to work for avoiding combinatorial explosion of types
    // template class L2Transfer<Elem<double, 2, 2>, Elem<double, 2, 2>>;

    // template class L2Transfer<Triangle<double, 1>,    Segment<double, 1, 2>>;
    // template class L2Transfer<Tetrahedron<double, 1>, Segment<double, 1, 3>>;
    // template class L2Transfer<Tetrahedron<double, 1>, Triangle<double, 1, 3>>;

//     template class L2Transfer<Triangle<double, 2>, Segment<double, 2>>;
//     template class L2Transfer<Tetrahedron<double, 2>, Segment<double, 2>>;

//     template class L2Transfer<Triangle<double, 2>, Segment<double, 1>>;
//     template class L2Transfer<Tetrahedron<double, 2>, Segment<double, 1>>;

//     template class L2Transfer<Triangle<double, 1>, Segment<double, 2>>;
//     template class L2Transfer<Tetrahedron<double, 1>, Segment<double, 2>>;
}
