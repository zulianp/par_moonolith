#ifndef MOONOLITH_BUILD_QUADRATURE_NON_CONVEX_HPP
#define MOONOLITH_BUILD_QUADRATURE_NON_CONVEX_HPP

#include "moonolith_polyhedron.hpp"
#include "moonolith_map_quadrature.hpp"
#include "moonolith_convex_decomposition.hpp"
#include "moonolith_transform.hpp"
#include "moonolith_build_quadrature.hpp"

namespace moonolith {

    ///@brief template method for building quadrature on physical element and mapping it to the reference element
    template<typename T>
    class BuildQuadratureNonConvexPolyhedra {
    public:
        //INPUT
        Quadrature<T, 3> q_rule;
        
        //use these if the polyhedron is convex
        Polyhedron<T> master;
        Polyhedron<T> slave;

        //use these if the polyhedron is non-convex for providing a convex decomposition
        Storage<Polyhedron<T>> master_convex;
        Storage<Polyhedron<T>> slave_convex;
        
        std::shared_ptr<Transform<T, 3, 3>> trafo_master;
        std::shared_ptr<Transform<T, 3, 3>> trafo_slave;

        //OUTPUT
        Storage<Quadrature<T, 3>> q_physical;
        Quadrature<T, 3> q_master;
        Quadrature<T, 3> q_slave;

        bool compute()
        {
            assert(trafo_master);
            assert(trafo_slave);

            const bool master_is_convex = master_convex.empty();
            const bool slave_is_convex  = slave_convex.empty();

            bool intersected = false;
            if(master_is_convex && !slave_is_convex) {
                intersected = compute_q_for_convex_with_non_convex(master, slave_convex);
            } else if(!master_is_convex && slave_is_convex) {
                intersected = compute_q_for_convex_with_non_convex(slave, master_convex);
            } else {
                //both are non-convex
                intersected = compute_q_for_non_convex(master_convex, slave_convex);
            }

            if(!intersected) { return false; }
        }

        void clear() {
            master_convex.clear();
            slave_convex.clear();
        }

        ///@brief convex polyehdron intersected with a convex-decomposition of a non-convex one
        bool compute_q_for_convex_with_non_convex(
            const Polyhedron<T> &convex_poly,
            const Storage<Polyhedron<T>> &non_convex)
        {

        }

        bool compute_q_for_non_convex(
            const Storage<Polyhedron<T>> &poly1,
            const Storage<Polyhedron<T>> &poly2)
        {

        }

        BuildQuadratureNonConvexPolyhedra()  {}
      
    private:
        

        ConvexDecomposition<T, 3> convexify;
        BuildQuadrature<Polyhedron<T>> build_q;
    };

}

#endif //MOONOLITH_BUILD_QUADRATURE_NON_CONVEX_HPP
