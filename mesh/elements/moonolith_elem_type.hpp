#ifndef MOONOLITH_ELEM_TYPE_HPP
#define MOONOLITH_ELEM_TYPE_HPP

namespace moonolith {

    enum ElemType {
        EDGE2  = 0,
        EDGE3  = 1,
        TRI3  = 2,
        TRI6  = 3,
        QUAD4 = 4,
        QUAD8 = 5,
        TET4  = 6,
        TET10 = 10,
        HEX8  = 11,
        HEX27 = 12,
        HEX1  = 13,
        TET1  = 14,
        TRI1  = 15,
        QUAD1 = 16,
        EDGE1 = 17,
        QUAD9 = 18,
        PRISM6 = 19,
        NODE1 = 20,
        INVALID
    };

    using FEType = moonolith::ElemType;
}

#endif //MOONOLITH_ELEM_TYPE_HPP
