#ifndef MOONOLITH_ELEM_SHAPE_HPP
#define MOONOLITH_ELEM_SHAPE_HPP

#include "moonolith_make_unique.hpp"
#include "moonolith_shape.hpp"
#include "moonolith_elem.hpp"
#include "moonolith_iso_parametric_transform_for_surface.hpp"

#include <iostream>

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

        using Vector   = typename super::Vector;
        using CoVector = typename super::CoVector;

        using Jacobian = std::array<T, CoDim*Dim>;
        using SolutionVector = moonolith::Vector<T, CoDim>;
        using SolutionMatrix = std::array<T, CoDim * CoDim>;

        ~ElemShape() {}

        ElemShape(Elem &elem,
            const T tol = 1e-10,
            const Integer max_it = 10000,
            const T accept_tol = 1e-6,
            const bool verbose = false)
        : elem_(&elem),
        tol_(tol),
        max_it_(max_it),
        accept_tol_(accept_tol),
        verbose_(verbose)
        {}

        void init(Elem &elem)
        {
            elem_ = &elem;
        }

        bool intersect(
            const Ray<T, CoDim> &ray,
            T &t) override
        {
            Point x_param;
            return intersect(ray, t, x_param);
        }

        bool intersect(
            const Ray<T, CoDim> &ray,
            T &t,
            Point &x_param) override
        {
            return intersect_gradient_descent(ray, t, x_param);
        } 

    private:
        Elem *elem_; 
        std::unique_ptr<IsoParametricTransformForSurface<Elem>> transform_;
        T tol_;
        Integer max_it_;
        T accept_tol_;
        bool verbose_;

        //buffers
        CoPoint isect, p, g;
        Jacobian J;
        std::array<T, Elem::NNodes> c;
        //Hessian of ref-element, Jacobian^T * Jacobian
        std::array<T, Dim*Dim> H, JtJ;

        //Jacobian^T * g, Jacobian^T * -ray.dir
        Vector Jtg, Jtndir;

        //Gradient and solution of opt-problem
        SolutionVector b, x;

        //Hessian of opt-problem
        SolutionMatrix A, A_inv;

        //g is the difference between the intersection and the point on the surface
        void assemble_gradient(
            const Ray<T, CoDim> &ray,
            const CoVector &g, 
            const Jacobian &J,
            SolutionVector &b
            )
        {
            mat_T_vec_mul<T, CoDim, Dim>(J, g, Jtg);

            for(int i = 0; i < Dim; ++i) {
                b[i] = Jtg[i];
            }

            b[Dim] = -dot(ray.dir, g);
        }

        void assemble_hessian(
            const Ray<T, CoDim> &ray,
            const Jacobian &J,
            const CoVector &g,
            const T nTn,
            const Point &x_param,
            SolutionMatrix &A)
        {
            A[Dim * CoDim + Dim] = nTn;

            mat_T_mat_mul<T, Dim, CoDim>(J, JtJ);
            mat_T_vec_mul(J, ray.dir, Jtndir);

            Jtndir *= -1.0;
            for(int i = 0; i < Dim; ++i) {
                A[i * CoDim + Dim] = Jtndir[i];
                A[Dim * CoDim + i] = Jtndir[i];
            }

            for(int i = 0; i < Elem::NNodes; ++i) {
                c[i] = dot(g, elem_->node(i));
            } 

            IsoParametric<Elem>::directional_second_derivative(
                *elem_,
                x_param,
                c,
                H
                );

            for(int i = 0; i < Dim; ++i) {
                const auto offset_i_dim   = i * Dim;
                const auto offset_i_codim = i * CoDim;

                for(int j = 0; j < Dim; ++j) {
                    const auto offset_ij = offset_i_dim + j;
                    A[offset_i_codim + j] = JtJ[offset_ij] + H[offset_ij];
                }
            }
        }

        bool intersect_gradient_descent(
            const Ray<T, CoDim> &ray,
            T &t,
            Point &x_param)
        {
            set_initial_guess(ray, t, x_param);

            g = isect - p;
            auto len_g = length(g);

            if(len_g < tol_) {
                return true;
            }

            for(Integer i = 0; i < max_it_; ++i) {
                elem_->jacobian(x_param, J);
                assemble_gradient(ray, g, J, b);

                for(int d = 0; d < Dim; ++d) {
                    x_param[d] += b[d];
                }

                t += b[Dim];

                elem_->point(x_param, p);
                ray.make(t, isect);
                g = isect - p;

                auto len_g = length(g);

                if(verbose_) {
                    std::cout << "-----------------------------\n";
                    std::cout << i << ") " << len_g << std::endl;
                    print(x_param);
                    print(p);
                    print(isect);
                    std::cout << "-----------------------------\n";
                }

                if(len_g < tol_) {
                    return true;
                }  
            }

            return len_g < accept_tol_;
        }   

        void set_initial_guess(
            const Ray<T, CoDim> &ray,
            T &t,
            Point &x_param)
        {
            ray.make(t, isect);

            if(!transform_) {
                transform_ = moonolith::make_unique< IsoParametricTransformForSurface<Elem> > (
                    *elem_, ray.dir, tol_, max_it_, accept_tol_, verbose_
                    );
            } else {
                transform_->init(*elem_, ray.dir);
            }

            //projection on surface
            fill(x_param, 0.0);
            if(!transform_->apply_inverse(isect, x_param)) {
                fill(x_param, 0.0);
            }

            transform_->apply(x_param, p);
            t = dot(p - ray.o, ray.dir);
            ray.make(t, isect);
        }

    };

    template<class Elem>
    std::unique_ptr< ElemShape<Elem> > make_shape(Elem &elem)
    {
        return moonolith::make_unique<ElemShape<Elem>>(elem);
    }


    template<class Elem>
    class OwnedElemShape final : public Shape<typename Elem::T, Elem::Dim, Elem::CoDim> {
    public:
        static const int Dim = Elem::Dim;
        static const int CoDim = Elem::CoDim;
        using T = typename Elem::T;      
        using super = Shape<T, Dim, CoDim>;
        using Point   = typename super::Point;
        using CoPoint = typename super::CoPoint;

        bool intersect(
            const Ray<T, CoDim> &ray,
            T &t) override
        {
           return shape_.intersect(ray, t);
        }

        bool intersect(
            const Ray<T, CoDim> &ray,
            T &t,
            Point &x_param) override
        {
            return shape_.intersect(ray, t, x_param);
        } 

        Elem &elem()
        {
            return elem_;
        }

        void init()
        {
            shape_.init(elem_);
        }

        OwnedElemShape(
            const T tol = 1e-10,
            const Integer max_it = 10000,
            const T accept_tol = 1e-6,
            const bool verbose = false)
        : elem_(), shape_(elem_, tol, max_it, accept_tol, verbose)
        {}

    public:
        Elem elem_;
        ElemShape<Elem> shape_;
    };
}

#endif //MOONOLITH_ELEM_SHAPE_HPP
