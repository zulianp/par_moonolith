#ifndef MOONOLITH_ELEM_SHAPE_HPP
#define MOONOLITH_ELEM_SHAPE_HPP

#include "moonolith_shape.hpp"

namespace moonolith {
    template<class Elem>
    class ElemShape final : public Shape<typename Elem::T, Elem::Dim, Elem::CoDim> {
    public:
        static const int Dim = Elem::Dim;
        static const int CoDim = Elem::CoDim;
        using T = typename Elem::T;

        using super = Shape<T, Dim, CoDim>;
        
        using Point   = typename super::Point;
        using CoPoint = typename super::CoPoint;

        ~ElemShape() {}

        ElemShape(Elem &elem)
        : elem_(elem) 
        {}

        bool intersect(
            const Ray<T, CoDim> &ray,
            T &t) override
        {
            // Point x_param;
            // return intersect(ray, t, x_param);

            return false;
        }

        bool intersect(
            const Ray<T, CoDim> &ray,
            T &t,
            Point &x_param) override
        {

            return false;
        }  

        Elem &elem_; 
    };
}

#endif //MOONOLITH_ELEM_SHAPE_HPP
