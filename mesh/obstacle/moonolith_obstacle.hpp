#ifndef MOONOLITH_OBSTACLE_HPP
#define MOONOLITH_OBSTACLE_HPP

#include "moonolith_function_space.hpp"
#include "moonolith_matrix_inserter.hpp"
#include "moonolith_ray_casting_tree.hpp"

#include <unordered_set>
#include <vector>

namespace moonolith {

    template <typename T, int PhysicalDim>
    class Obstacle {
    public:
        using Tree = moonolith::RayCastingTree<T, PhysicalDim>;
        using Collection = moonolith::Mesh<T, PhysicalDim>;
        using SpaceT = moonolith::FunctionSpace<Collection>;
        using Adapter = typename Tree::DataType;
        using Elem = moonolith::Elem<T, PhysicalDim - 1, PhysicalDim>;
        using QuadratureT = moonolith::Quadrature<T, PhysicalDim - 1>;

        class ObstacleBuffers {
        public:
            MatrixInserter<T> B, D, Q, Q_inv;
            MatrixInserter<T> gap, normal;
            MatrixInserter<T> is_glue;
            MatrixInserter<T> is_contact;
        };

        // MassMatrix?

        // Node transformation (normal-tangential coordinate system)

        // Gap function

        Obstacle(std::shared_ptr<Tree> tree) : tree_(std::move(tree)) {}

        void assemble(const std::unordered_set<int> &tags, SpaceT &space) {
            auto &mesh = space.mesh();
            const Integer n_elements = mesh.n_elements();

            std::shared_ptr<Elem> elem;

            for (Integer i = 0; i < n_elements; ++i) {
                make(space, mesh.elem(i), elem);
            }
        }

        static int order_of_quadrature(const Elem &e) {
            if (e.is_simplex()) {
                return e.order();
            } else {
                return e.order() * (PhysicalDim - 1);
            }
        }

        void init_quadrature(const Elem &e) {
            int order = order_of_quadrature(e);
            if (!e.is_affine()) {
                // assumes tensor product
                order = order + (order - 1) * 2;
            }

            if (order == current_quadrature_order_) return;

            if (e.is_affine()) {
                Gauss::get(order, quadrature_);
                assert(!quadrature_.empty());
            }
        }

    private:
        std::shared_ptr<Tree> tree_;
        int current_quadrature_order_{-1};
        QuadratureT quadrature_;
    };
}  // namespace moonolith

#endif  // MOONOLITH_OBSTACLE_HPP
