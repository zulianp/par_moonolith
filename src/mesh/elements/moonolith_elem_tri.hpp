#ifndef MOONOLITH_ELEM_TRI_HPP
#define MOONOLITH_ELEM_TRI_HPP

#include "moonolith_polygonal_element.hpp"
#include "moonolith_elem.hpp"
#include "moonolith_gauss_quadrature_rule.hpp"
#include "moonolith_polygon_impl.hpp"

namespace moonolith {

    template<typename T, int Order_, int CoDim_ = 2>
    class Tri : public PolygonalElement<T, CoDim_> {
    public:
        virtual ~Tri() {}
    };

    template<typename T, int Order, int CoDim>
    class GaussQRule< Tri<T, Order, CoDim> > {
    public:
        static bool get(const Integer order, Quadrature2<T> &q) {
            return Gauss::get(order, q);
        }
    };

}

#endif //MOONOLITH_ELEM_TRI_HPP
