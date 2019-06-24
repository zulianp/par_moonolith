#ifndef UTOPIA_INCOMPLETE_INTERSECTION_REMOVER_HPP
#define UTOPIA_INCOMPLETE_INTERSECTION_REMOVER_HPP

#include "moonolith_matrix_inserter.hpp"
#include "moonolith_communicator.hpp"
#include "moonolith_expanding_array.hpp"
#include <list>

namespace moonolith {

    template<typename T>
    class IncompleteIntersectionRemover {
    public:
        IncompleteIntersectionRemover(Communicator &comm)
        : measure(comm)
        {}

        inline void clear()
        {
            measure.clear();
            is_measure_complete.clear();
            true_measure.clear();
            touched.clear();
            has_incomplete = false;
        }

        template<class SpaceT>
        void determine_complete(const SpaceT &space)
        {
            const std::size_t n_elems = space.mesh().n_elements();

            space.mesh().measure(true_measure);
            measure.finalize(n_elems);

            is_measure_complete.resize(n_elems);
            std::fill(is_measure_complete.begin(), is_measure_complete.end(), false);

            touched.resize(n_elems);
            std::fill(touched.begin(), touched.end(), false);

            std::size_t offset = space.mesh().local_element_offset();

            has_incomplete = false;

            for(auto it = measure.m_matrix.iter(); it; ++it) {
                const std::size_t idx = it.row() - offset;
                assert(idx < n_elems);

                const T complete_measure = true_measure[idx];
                const T computed_measure = *it;
                const T ratio = std::abs((computed_measure - complete_measure)/complete_measure);

                // logger() << complete_measure << ", " << computed_measure << ", " << ratio << std::endl;
               
                is_measure_complete[idx] = approxeq(ratio, 0.0, 1e-2);
                touched[idx] = true;

                if(!is_measure_complete[idx]) {
                    has_incomplete = true;
                }
            }

            // print(buffers.is_measure_complete, std::cout);
        }

        template<class SpaceT>
        void zero_out_incomplete(const SpaceT &space, SparseMatrix<T> &mat)
        {
            if(!has_incomplete) return;

            std::size_t n = is_measure_complete.size();

            std::list<Integer> to_remove;

            for(std::size_t i = 0; i < n; ++i) {
                if(!touched[i]) continue;
                if(is_measure_complete[i]) continue;

                const auto &dofs = space.dofs(i);

                for(auto d : dofs) {
                    to_remove.push_back(d);
                }
            }

            mat.remove_rows(std::begin(to_remove), std::end(to_remove));
        }

        //used to remove incomplete intersections
        MatrixInserter<T> measure;
        Storage<bool> is_measure_complete;
        Storage<bool> touched;
        Storage<T>    true_measure;
        bool has_incomplete;
    };
}

#endif //UTOPIA_INCOMPLETE_INTERSECTION_REMOVER_HPP
