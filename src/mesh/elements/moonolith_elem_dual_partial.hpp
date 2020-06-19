#ifndef MOONOLITH_ELEM_DUAL_PARTIAL_HPP
#define MOONOLITH_ELEM_DUAL_PARTIAL_HPP

#include "moonolith_assembly.hpp"
#include "moonolith_elem.hpp"
#include "moonolith_expanding_array.hpp"
#include "moonolith_fe.hpp"
#include "moonolith_matrix.hpp"
#include "moonolith_vector.hpp"

namespace moonolith {

    template <class Elem>
    class DualWeightsPartial {
    public:
        static const int NNodes = Elem::NNodes;
        static const int Dim = Elem::Dim;
        using T = typename Elem::T;
        using Quadrature = moonolith::Quadrature<T, Dim>;

        void weights(Elem &e, const Storage<Quadrature> &qs, Matrix<T, NNodes, NNodes> &w) {
            for (const auto &q : qs) {
                fe_.init(e, q, true, false, true);
                assemble_mass_matrix(fe_, fe_, mass_matrix_);
            }

            // mass_matrix_.describe(std::cout);
            mass_matrix_.sum_cols(diag_);

            // resize(col_, e.n_nodes());
            // col_.set(0.0);

            invert(mass_matrix_.values, inv_mass_matrix_.values);

            w = inv_mass_matrix_;

            for (int i = 0; i < NNodes; ++i) {
                for (int j = 0; j < NNodes; ++j) {
                    w(i, j) *= diag_[i];
                }
            }
        }

    private:
        FE<Elem> fe_;
        Matrix<T, NNodes, NNodes> mass_matrix_;
        Matrix<T, NNodes, NNodes> inv_mass_matrix_;
        Vector<T, NNodes> diag_;
        // Vector<T, NNodes> col_;
    };

}  // namespace moonolith

#endif  // MOONOLITH_ELEM_DUAL_PARTIAL_HPP
