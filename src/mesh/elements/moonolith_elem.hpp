#ifndef MOONOLITH_ELEM_HPP
#define MOONOLITH_ELEM_HPP

#include "par_moonolith_config.hpp"
#include "moonolith_vector.hpp"
#include "moonolith_map_quadrature.hpp"

#include <array>
#include <functional>

namespace moonolith {

    template<typename T, int Dim_, int CoDim_>
    class FE {
    public:
        static const int Dim = Dim_;
        static const int CoDim = CoDim_;

        virtual ~FE() {}

        // virtual void init(const Quadrature<T, Dim> &q)   = 0;
        virtual T fun(const Integer i, const Integer qp) = 0;
        virtual void grad(const Integer i, const Integer qp, Vector<T, Dim> &g) = 0;
        virtual void jacobian(const Integer qp, std::array<T, CoDim*Dim> &J)    = 0;
        virtual uint n_quad_points() const = 0;
        virtual uint n_shape_functions() const = 0;

        virtual bool has_fun() const = 0;
        virtual bool has_grad() const = 0;
        virtual bool has_jacobian() const = 0;
    };

    template<typename T, int Dim_, int CoDim_>
    class Elem {
    public:
        static const int Dim = Dim_;
        static const int CoDim = CoDim_;
        
        using Vector   = moonolith::Vector<T, Dim>;
        using CoVector = moonolith::Vector<T, CoDim>;
        
        using Point   = moonolith::Vector<T, Dim>;
        using CoPoint = moonolith::Vector<T, CoDim>;

        virtual T fun(const Integer i, const Point &p) = 0;
        virtual void grad(const Integer i, const Point &p, Vector &g) = 0;
        virtual void jacobian(const Point &p, std::array<T, CoDim*Dim> &J) = 0;
        virtual void affine_approx_jacobian(std::array<T, CoDim*Dim> &J)   = 0;
        virtual void point(const Point &p, CoPoint &q) = 0;
       
        virtual const CoPoint &node(const Integer i) const = 0;
        virtual CoPoint &node(const Integer i) = 0;

        virtual bool is_affine() const = 0;
    };

    template<class Elem>
    class Affine {
    public:

        static const int Dim    = Elem::Dim;
        static const int CoDim  = Elem::CoDim;
        static const int NNodes = Elem::NNodes;

        using T = typename Elem::T;

        using Vector   = moonolith::Vector<T, Dim>;
        using CoVector = moonolith::Vector<T, CoDim>;
        
        using Point   = moonolith::Vector<T, Dim>;
        using CoPoint = moonolith::Vector<T, CoDim>;

        inline static void jacobian(
            Elem &elem,
            std::array<T, CoDim*Dim> &J)
        {
            const auto &p0 = elem.node(0);

            for(int i = 0; i < CoDim; ++i) {
                const int i_offset = i * Dim;

                for(int j = 1; j < 3; ++j) {
                    J[i_offset + j-1] = elem.node(j)[i] - p0[i];
                }
            }
        }

    };

    template<class Elem>
    class IsoParametric {
    public:
        static const int Dim    = Elem::Dim;
        static const int CoDim  = Elem::CoDim;
        static const int NNodes = Elem::NNodes;

        using T = typename Elem::T;

        using Vector   = moonolith::Vector<T, Dim>;
        using CoVector = moonolith::Vector<T, CoDim>;
        
        using Point   = moonolith::Vector<T, Dim>;
        using CoPoint = moonolith::Vector<T, CoDim>;

        inline static void jacobian(
            Elem &elem,
            const Point &p,
            std::array<T, CoDim*Dim> &J)
        {
            std::fill(std::begin(J), std::end(J), 0.);

            Vector g;
            for(int k = 0; k < NNodes; ++k) {
                elem.grad(k, p, g);

                for(int i = 0; i < CoDim; ++i) {
                    const int i_offset = i * Dim;

                    for(int j = 0; j < Dim; ++j) {
                        const int idx = i_offset + j;
                        J[idx] += elem.node(k)[i] * g[j];
                    }
                }
            }
        }


        // c := dot(nodes, dir)
        inline static void directional_second_derivative(
            Elem &elem,
            const Point &p,
            const std::array<T, NNodes> &c,
            std::array<T, Dim*Dim> &H)
        {
            std::fill(std::begin(H), std::end(H), 0.0);

            std::array<T, Dim*Dim> hessian;

            for(int i = 0; i < NNodes; ++i) {
                elem.hessian(i, p, hessian);

                for(int k = 0; k < Dim; ++k) {
                    const int k_offset = k * Dim;
                    
                    for(int l = 0; l < Dim; ++l) {
                        const int kl_offset = k_offset + l;
                        H[kl_offset] += c[i] * hessian[k_offset];
                    }
                }
            }
        }

        inline static void directional_second_derivative(
            Elem &elem,
            const Point &p,
            const CoVector &dir,
            std::array<T, Dim*Dim> &H)
        {
            std::array<T, NNodes> c;

            for(int i = 0; i < NNodes; ++i) {
                c[i] = dot(dir, elem.node(i));
            }

            directional_second_derivative(elem, p, c, H);
        }

        inline static void point(
            Elem &elem,
            const Point &p,
            CoPoint &q)
        {
            q = elem.node(0);
            q *= elem.fun(0, p);

            for(int i = 1; i < NNodes; ++i) {
                q += elem.fun(i, p) * elem.node(i);
            }
        }

    };

    template<class Elem>
    class Reference {};

}

#endif //MOONOLITH_ELEM_HPP
