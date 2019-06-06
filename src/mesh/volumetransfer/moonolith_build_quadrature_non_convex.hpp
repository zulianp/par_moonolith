#ifndef MOONOLITH_BUILD_QUADRATURE_NON_CONVEX_HPP
#define MOONOLITH_BUILD_QUADRATURE_NON_CONVEX_HPP

#include "moonolith_polyhedron.hpp"
#include "moonolith_map_quadrature.hpp"
#include "moonolith_convex_decomposition.hpp"
#include "moonolith_transform.hpp"
#include "moonolith_build_quadrature.hpp"

namespace moonolith {

    template<typename T, int Dim, int CoDim>
    class BuildQuadratureNonConvex {};


    template<typename T>
    class BuildQuadratureNonConvex<T, 2, 2> {
    public:
        //INPUT
        Quadrature<T, 2> q_rule;

        // Use these if the polyhedron is convex
        Polygon<T, 2> master;
        Polygon<T, 2> slave;

        std::shared_ptr<Transform<T, 2, 2>> trafo_master;
        std::shared_ptr<Transform<T, 2, 2>> trafo_slave;

        //OUTPUT
        Storage<Quadrature<T, 2>> q_physical;
        Quadrature<T, 2> q_master;
        Quadrature<T, 2> q_slave;

    };

    ///@brief template method for building quadrature on physical element and mapping it to the reference element.
    /// Call clear before each use of compute
    template<typename T>
    class BuildQuadratureNonConvex<T, 3, 3> {
    public:
        //INPUT
        Quadrature<T, 3> q_rule;

        // Use these if the polyhedron is convex
        Polyhedron<T> master;
        Polyhedron<T> slave;
        // OR
        // Use these if the polyhedron is non-convex for providing a convex decomposition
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

            T vol_master = 0.0;
            T vol_slave  = 0.0;

            bool intersected = false;
            if(master_is_convex && !slave_is_convex) {
                intersected = compute_q_for_convex_with_non_convex(master, slave_convex);

                vol_master = measure(master);
                vol_slave  = measure(slave_convex);

            } else if(!master_is_convex && slave_is_convex) {
                intersected = compute_q_for_convex_with_non_convex(slave, master_convex);

                vol_master = measure(master_convex);
                vol_slave  = measure(slave);
            } else {
                //both are non-convex
                intersected = compute_q_for_non_convex(master_convex, slave_convex);

                vol_master = measure(master_convex);
                vol_slave  = measure(slave_convex);
            }

            if(!intersected) { return false; }

            const auto n_q_rules = q_physical.size();

            std::size_t n_qp = 0;
            for(std::size_t i = 0; i < n_q_rules; ++i) {
                n_qp += q_physical[i].n_points();
            }

            q_master.resize(n_qp);
            q_slave.resize(n_qp);

            std::size_t idx = 0;
            for(std::size_t i = 0; i < n_q_rules; ++i) {
                const auto n = q_physical[i].n_points();

                for(std::size_t k = 0; k < n; ++k, ++idx) {
                    trafo_master->apply_inverse(q_physical[i].point(k), q_master.point(idx));
                    trafo_slave->apply_inverse(q_physical[i].point(k),  q_slave.point(idx));

                    q_master.weights[idx] = q_physical[i].weights[k] / vol_master;
                    q_slave.weights[idx]  = q_physical[i].weights[k] / vol_slave;
                }

            }

            return true;
        }

        void clear() {
            master_convex.clear();
            slave_convex.clear();
        }

        BuildQuadratureNonConvex<T, 3, 3>()  {}

    private:
        ConvexDecomposition<T, 3> convexify;
        BuildQuadrature<Polyhedron<T>> build_q;

        ///@brief convex polyehdron intersected with a convex-decomposition of a non-convex one
        bool compute_q_for_convex_with_non_convex(
            const Polyhedron<T> &convex_poly,
            const Storage<Polyhedron<T>> &non_convex)
        {
            const auto n = non_convex.size();

            q_physical.resize(n);

            std::size_t idx = 0;
            for(std::size_t i = 0; i < n; ++i) {

                if(build_q.apply(q_rule, convex_poly, non_convex[i], q_physical[idx])) {
                    idx++;
                }

            }

            //actual intersections
            q_physical.resize(idx);
        }

        bool compute_q_for_non_convex(
            const Storage<Polyhedron<T>> &poly1,
            const Storage<Polyhedron<T>> &poly2)
        {
            const auto n1 = poly1.size();
            const auto n2 = poly1.size();

            q_physical.resize(n1*n2);

            std::size_t idx = 0;
            for(std::size_t i = 0; i < n1; ++i) {
                for(std::size_t j = 0; j < n2; ++j) {

                    if(build_q.apply(q_rule, poly1[i], poly2[j], q_physical[idx])) {
                        idx++;
                    }
                }
            }

            //actual intersections
            q_physical.resize(idx);
        }
    };

}

#endif //MOONOLITH_BUILD_QUADRATURE_NON_CONVEX_HPP
