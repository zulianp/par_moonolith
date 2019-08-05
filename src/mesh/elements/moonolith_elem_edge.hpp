#ifndef MOONOLITH_ELEM_EDGE_HPP
#define MOONOLITH_ELEM_EDGE_HPP

#include "moonolith_elem.hpp"
#include "moonolith_gauss_quadrature_rule.hpp"

namespace moonolith {

    template<typename T, int CoDim>
    class LineElement : public Elem<T, 1, CoDim> {
    public:
        virtual ~LineElement() {}
        virtual void make(Line<T, CoDim> &line) const = 0;
        virtual void make(PolyLine<T, CoDim> &line) const = 0;
    };

    template<typename T, int Order_, int CoDim_ = 1>
    class Edge : public LineElement<T, CoDim_> {
    public:
        static const int Order = Order_;
        virtual ~Edge() {}
    };


    template<class Elem>
    inline void make(const Elem &elem, Line<typename Elem::T, Elem::CoDim> &poly) {
        static_assert(Elem::Dim == 1, "only for line elements");
        poly.p0 = elem.node(0);
        poly.p1 = elem.node(1);
    }

    template<class Elem>
    inline void make(const Elem &elem, Storage<typename Elem::CoPoint> &poly) {
        //FIXME make class for this
        static_assert(Elem::Dim == 1, "only for line elements");
        static_assert(Elem::NNodes <= 3, "TODO missing cases");

        if(Elem::NNodes == 2 || elem.is_affine()) { 
            poly.resize(2);
            poly[0] = elem.node(0);
            poly[1] = elem.node(1);
        } else if(Elem::NNodes == 3) {
            poly.resize(3);
            poly[0] = elem.node(0);
            poly[1] = elem.node(2);
            poly[2] = elem.node(1);
        } else {
            assert(false);
        }
    }

    template<typename T, int Order, int CoDim>
    class GaussQRule< Edge<T, Order, CoDim> > {
    public:
        static bool get(const Integer order, Quadrature1<T> &q) {
            return Gauss::get(order, q);
        }
    };

    template<typename T, int Order, int CoDim>
    inline void make(const Edge<T, Order, CoDim> &elem, Line<T, CoDim> &poly) {
        elem.make(poly);
    }

    template<typename T, int Order, int CoDim>
    inline void make(const Edge<T, Order, CoDim> &elem, PolyLine<T, CoDim> &poly_line) {
        elem.make(poly_line);
    }

    template<typename T, int CoDim>
    inline void make(const Elem<T, 1, CoDim> &elem, PolyLine<T, CoDim> &poly_line) {
        auto l = dynamic_cast<const LineElement<T, CoDim> *>(&elem);
        if(!l) {
            assert(false);
            return;
        }

        l->make(poly_line);
    } 

    template<typename T, int CoDim>
    inline void make(const Elem<T, 1, CoDim> &elem, Line<T, CoDim> &line) {
        auto l = dynamic_cast<const LineElement<T, CoDim> *>(&elem);
        if(!l) {
            assert(false);
            return;
        }

        l->make(line);
    }

}

#endif //MOONOLITH_ELEM_EDGE_HPP
