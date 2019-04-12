#ifndef MOONOLITH_SHAPE_HPP
#define MOONOLITH_SHAPE_HPP

#include "moonolith_ray.hpp"

namespace moonolith {

	template<typename T, int Dim, int ParamDim = Dim>
	class Shape {
	public:
        using Point = moonolith::Vector<T, Dim>;
        using ParamPoint = moonolith::Vector<T, ParamDim>;

		virtual ~Shape() {}

		virtual bool intersect(
			const Ray<T, Dim> &ray,
			T &t) 
        {
            ParamPoint x_param;
            return intersect(ray, t, x_param);
        }

        virtual bool intersect(
            const Ray<T, Dim> &ray,
            T &t,
            ParamPoint &x_param)
        {
            return intersect(ray, t, x_param.x);
        }

        virtual bool intersect(
            const Ray<T, Dim> &ray,
            T &t,
            T &x_param) = 0;
	};

}


#endif //MOONOLITH_SHAPE_HPP
