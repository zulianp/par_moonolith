#ifndef MOONOLITH_ELEM_POLYMORPHIC_HPP
#define MOONOLITH_ELEM_POLYMORPHIC_HPP

#include "moonolith_elem.hpp"
#include "moonolith_elem_segment.hpp"
#include "moonolith_elem_triangle.hpp"
#include "moonolith_elem_quad.hpp"
#include "moonolith_elem_tetrahedron.hpp"
#include "moonolith_elem_hexahedron.hpp"

namespace moonolith {

    template<typename T, int CoDim>
    class MakePolyhedron<Elem<T, 3, CoDim>> {
    public:
        template<class Any>
        static void apply(const Elem<T, 3, CoDim> &e, Any &poly)
        {
            switch(e.type()) {
                case TET4:
                {
                    MakePolyhedron< Tetrahedron<T, 1, CoDim> >::apply(e, poly);
                    break;
                }
                case TET10:
                {
                    MakePolyhedron< Tetrahedron<T, 2, CoDim> >::apply(e, poly);
                    break;
                }
                case TET1:
                {
                    MakePolyhedron< Tetrahedron<T, 0, CoDim> >::apply(e, poly);
                    break;
                }
                case HEX8:
                {
                    MakePolyhedron< Hexahedron<T, 1, CoDim> >::apply(e, poly);
                    break;
                }
                case HEX27:
                {
                    MakePolyhedron< Hexahedron<T, 2, CoDim> >::apply(e, poly);
                    break;
                }
                case HEX1:
                {
                    MakePolyhedron< Hexahedron<T, 0, CoDim> >::apply(e, poly);
                    break;
                }
                default:
                {
                    assert(false && "implement me");
                    break;
                }
            }
        }
    };

    template<typename T, int CoDim>
    class MakePolygon<Elem<T, 2, CoDim>> {
    public:
        template<class Any>
        static void apply(const Elem<T, 2, CoDim> &e, Any &poly)
        {
            switch(e.type()) {
                case TRI1:
                {
                    MakePolygon< Triangle<T, 0, CoDim> >::apply(e, poly);
                    break;
                }
                case TRI3:
                {
                    MakePolygon< Triangle<T, 1, CoDim> >::apply(e, poly);
                    break;
                }
                case TRI6:
                {
                    MakePolygon< Triangle<T, 2, CoDim> >::apply(e, poly);
                    break;
                }
                case QUAD1:
                {
                    MakePolygon< Quad<T, 0, CoDim> >::apply(e, poly);
                    break;
                }
                case QUAD4:
                {
                    MakePolygon< Quad<T, 1, CoDim> >::apply(e, poly);
                    break;
                }
                case QUAD8:
                {
                    MakePolygon< Quad<T, 2, CoDim> >::apply(e, poly);
                    break;
                }
                default:
                {
                    assert(false && "implement me");
                    break;
                }
            }
        }
    };
}

#endif //MOONOLITH_ELEM_POLYMORPHIC_HPP
