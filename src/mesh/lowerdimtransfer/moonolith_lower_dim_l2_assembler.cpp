#include "moonolith_lower_dim_l2_assembler_impl.hpp"
#include "moonolith_elem.hpp"

#include "moonolith_elem_edge2.hpp"
#include "moonolith_elem_tri3.hpp"

namespace moonolith {

    template class LowerDimL2Transfer<Edge2<double, 2>, Edge2<double, 2>>;
    template class LowerDimL2Transfer<Edge3<double, 2>, Edge3<double, 2>>;

    template class LowerDimL2Transfer<Tri3<double, 3>, Tri3<double, 3>>;
    template class LowerDimL2Transfer<Tri6<double, 3>, Tri6<double, 3>>;

    template class LowerDimL2Transfer<Quad4<double, 3>, Quad4<double, 3>>;
    template class LowerDimL2Transfer<Quad8<double, 3>, Quad8<double, 3>>;
    template class LowerDimL2Transfer<Quad9<double, 3>, Quad9<double, 3>>;

    template class LowerDimL2Transfer<Elem<double, 1, 2>, Elem<double, 1, 2>>;
    template class LowerDimL2Transfer<Elem<double, 2, 3>, Elem<double, 2, 3>>;
    // template class LowerDimL2Transfer<Elem<double, 3, 2>, Elem<double, 3, 2>>;
}