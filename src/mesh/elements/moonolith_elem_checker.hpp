#ifndef MOONOLITH_ELEM_CHECKER_HPP
#define MOONOLITH_ELEM_CHECKER_HPP

#include "moonolith_elem.hpp"

#include <limits>
#include <cassert>

namespace moonolith {

    template<class Elem>
    class ElemChecker {
    public:
        static const int Dim    = Elem::Dim;
        static const int CoDim  = Elem::CoDim;
        static const std::size_t NNodes = Elem::NNodes;
        static const int Order  = Elem::Order;

        static_assert(Dim == CoDim, "check only done for Dim == Codim");

        using T       = typename Elem::T;
        using Point   = typename Elem::Point;
        using Vector  = typename Elem::Vector;
        using CoPoint = typename Elem::CoPoint;

        static bool check(const T tol = std::numeric_limits<T>::epsilon())
        {
            bool ok = true;
            bool failed = false;

            std::array<Point, NNodes> ref_nodes;
            Reference<Elem>::points(ref_nodes);

            Point b;
            Elem e;
            for(int i = 0; i < NNodes; ++i) {
                e.node(i) = ref_nodes[i];
                b += ref_nodes[i];
            }

            b /= NNodes;

            //check Lagrange property
            for(int i = 0; i < NNodes; ++i) {
                const T f = e.fun(i, ref_nodes[i]);
                ok = approxeq(f, 1.0, tol);

                if(!ok) {
                    std::cerr << "[Error] f(" << i << ", " << i << ") != 1" << std::endl;
                    assert(ok);
                }

                failed = failed || !ok; 

                for(int j = 0; j < NNodes; ++j) {
                    if(j == i) continue;

                    const T f = e.fun(i, ref_nodes[j]);
                    ok = approxeq(f, 0.0, tol); 
                   
                    if(!ok) {
                        std::cerr << "[Error] f(" << i << ", " << j << ") != 0.0" << std::endl;
                        assert(ok);
                    }

                    failed = failed || !ok;
                }
            }

            const T h = 0.00001;
            
            //check gradients
            Vector fd_g, g;
            for(int i = 0; i < NNodes; ++i) {

                auto f = e.fun(i, b);
                for(int d = 0; d < Dim; ++d) {
                    Point p = b;
                    p[d] += h;

                    auto fph = e.fun(i, p);

                    fd_g[d] = (fph - f)/h;
                }

                e.grad(i, b, g);

                ok = approxeq(fd_g, g, h * 10); 

                if(!ok) {
                    std::cerr << "[Error] grad(" << i << ") is wrong!" << std::endl;
                    assert(ok);
                }

                
                failed = failed || !ok;
            }


            std::array<T, CoDim * Dim> J;
            e.jacobian(b, J);

            for(int i = 0; i < CoDim; ++i) {
                ok = approxeq(J[i*Dim + i], 1.0, tol); assert(ok);

                for(int j = 0; j < Dim; ++j) {
                    if(i == j) continue;

                    ok = approxeq(J[i*Dim + j], 0.0, tol); assert(ok);
                }
            }

            return !failed;
        }

    };
}

#endif //MOONOLITH_ELEM_CHECKER_HPP
