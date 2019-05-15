#ifndef MOONOLITH_FE_HPP
#define MOONOLITH_FE_HPP

#include "par_moonolith_config.hpp"
#include "moonolith_vector.hpp"
#include "moonolith_matrix.hpp"
#include "moonolith_elem.hpp"

#include <array>

namespace moonolith {

    template<typename T, int Dim_, int CoDim_>
    class FEInterface {
    public:
        static const int Dim = Dim_;
        static const int CoDim = CoDim_;

        using Jacobian = moonolith::Matrix<T, CoDim, Dim>;

        virtual ~FEInterface() {}

        // virtual void init(const Quadrature<T, Dim> &q)   = 0;
        virtual T fun(const Integer i, const Integer qp) = 0;
        virtual void grad(const Integer i, const Integer qp, Vector<T, Dim> &g) = 0;
        virtual void jacobian(const Integer qp, Jacobian &J) = 0;
        virtual T dx(const Integer qp);
        virtual uint n_quad_points() const = 0;
        virtual uint n_shape_functions() const = 0;

        virtual bool has_fun() const = 0;
        virtual bool has_grad() const = 0;
        virtual bool has_jacobian() const = 0;
    };

    template<class Elem>
    class FE final : public FEInterface<typename Elem::T, Elem::Dim, Elem::CoDim> {
    public:
       static const int Dim    = Elem::Dim;
       static const int CoDim  = Elem::CoDim;
       static const int NNodes = Elem::NNodes;

       using T        = typename Elem::T;
       using Point    = typename Elem::Point;
       using Vector   = typename Elem::Vector;
       
       using CoPoint  = typename Elem::CoPoint;
       using CoVector = typename Elem::CoVector;

       using Jacobian = moonolith::Matrix<T, CoDim, Dim>;

        void init(
            const Elem &e,
            const Quadrature<T, Dim> &q,
            const bool compute_fun,
            const bool compute_grad,
            const bool compute_jacobian) 
        {   
            auto n_qp = q.n_points();

            if(compute_fun) {
                for(int i = 0; i < NNodes; ++i) {
                    fun_[i].resize(n_qp);

                    for(std::size_t k = 0; k < n_qp; ++k) {
                        fun_[i][k] = e.fun(i, q.points[k]);
                    }
                }
            }

            if(compute_grad) {
                for(int i = 0; i < NNodes; ++i) {
                    grad_[i].resize(n_qp);

                    for(std::size_t k = 0; k < n_qp; ++k) {
                        e.grad(i, q.points[k], grad_[i][k]);
                    }
                }
            }

            if(compute_jacobian) {
                jacobian_.resize(n_qp);
                dx_.resize(n_qp);

                if(e.is_affine()) {
                    e.affine_approx_jacobian(jacobian_[0]);
                    auto det_JxM = moonolith::measure(jacobian_[0]) * e.reference_measure();

                    for(std::size_t k = 0; k < n_qp; ++k) {
                        dx_[k] = det_JxM * q.weights[k];
                    }

                    for(std::size_t k = 1; k < n_qp; ++k) {
                        jacobian_[k] = jacobian_[0];
                    }

                } else {
                    auto ref_M = e.reference_measure();

                    for(std::size_t k = 0; k < n_qp; ++k) {
                        e.jacobian(q.points[k], jacobian_[k]);
                        dx_[k] = ref_M * moonolith::measure(jacobian_[k]) * q.weights[k];
                    }
                    
                }
            }
        }

        inline T fun(const Integer i, const Integer qp) override 
        {

        }

        inline T dx(const Integer qp) override
        {
           return dx_[qp];
        }
        
        void grad(const Integer i, const Integer qp, Vector &g) override 
        {

        }
        
        void jacobian(const Integer qp, Jacobian &J) override 
        {

        }
        
        uint n_quad_points() const override 
        {

        }
        
        uint n_shape_functions() const override 
        {

        }
        
        bool has_fun() const override 
        {

        }
        
        bool has_grad() const override 
        {

        }
        
        bool has_jacobian() const override 
        {

        }

    private:
        std::array<Storage<T>, NNodes> fun_;
        std::array<Storage<Vector>, NNodes> grad_;

        Storage<Jacobian> jacobian_;
        Storage<Jacobian> dx_;
    };

}

#endif //MOONOLITH_FE_HPP
