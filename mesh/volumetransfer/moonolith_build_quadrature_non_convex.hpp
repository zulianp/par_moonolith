#ifndef MOONOLITH_BUILD_QUADRATURE_NON_CONVEX_HPP
#define MOONOLITH_BUILD_QUADRATURE_NON_CONVEX_HPP

#include "moonolith_build_quadrature.hpp"
#include "moonolith_convex_decomposition.hpp"
#include "moonolith_map_quadrature.hpp"
#include "moonolith_polyhedron.hpp"
#include "moonolith_transform.hpp"

namespace moonolith {

    template <typename T, int Dim, int PhysicalDim>
    class BuildQuadratureNonAffine {};

    ///@brief template method for building quadrature on physical element and mapping it to the reference element.
    template <typename T>
    class BuildQuadratureNonAffine<T, 3, 3> {
    public:
        // INPUT
        Quadrature<T, 3> q_rule;
        Storage<Polyhedron<T>> master;
        Storage<Polyhedron<T>> slave;

        std::shared_ptr<Transform<T, 3, 3>> trafo_master;
        std::shared_ptr<Transform<T, 3, 3>> trafo_slave;

        // OUTPUT
        Storage<Quadrature<T, 3>> q_physical;
        Quadrature<T, 3> q_master;
        Quadrature<T, 3> q_slave;

        bool compute() {
            assert(trafo_master);
            assert(trafo_slave);

            assert(!master.empty());
            assert(!slave.empty());

            if (!compute_q_for_non_convex(master, slave)) {
                return false;
            }

            const auto vol_master = measure(master);
            const auto vol_slave = measure(slave);

            const Integer n_q_rules = q_physical.size();

            Integer n_qp = 0;
            for (Integer i = 0; i < n_q_rules; ++i) {
                n_qp += q_physical[i].n_points();
            }

            q_master.resize(n_qp);
            q_slave.resize(n_qp);

            Integer idx = 0;
            for (Integer i = 0; i < n_q_rules; ++i) {
                const auto n = q_physical[i].n_points();

                for (Integer k = 0; k < n; ++k, ++idx) {
                    trafo_master->apply_inverse(q_physical[i].point(k), q_master.point(idx));
                    trafo_slave->apply_inverse(q_physical[i].point(k), q_slave.point(idx));

                    q_master.weights[idx] = q_physical[i].weights[k] / vol_master;
                    q_slave.weights[idx] = q_physical[i].weights[k] / vol_slave;
                }
            }

            return true;
        }

        void clear() {
            master.clear();
            slave.clear();
        }

        BuildQuadratureNonAffine<T, 3, 3>() {}

    private:
        // ConvexDecomposition<T, 3> convexify;
        BuildQuadrature<Polyhedron<T>> build_q;

        bool compute_q_for_non_convex(const Storage<Polyhedron<T>> &poly1, const Storage<Polyhedron<T>> &poly2) {
            const auto n1 = poly1.size();
            const auto n2 = poly2.size();

            q_physical.resize(n1 * n2);

            std::size_t idx = 0;
            for (std::size_t i = 0; i < n1; ++i) {
                for (std::size_t j = 0; j < n2; ++j) {
                    if (build_q.apply(q_rule, poly1[i], poly2[j], q_physical[idx])) {
                        idx++;
                    }
                }
            }

            // actual intersections
            q_physical.resize(idx);
            return idx > 0;
        }
    };

}  // namespace moonolith

#endif  // MOONOLITH_BUILD_QUADRATURE_NON_CONVEX_HPP
