#ifndef MOONOLITH_N_TREE_BOUND_SYNCHRONIZE_HPP
#define MOONOLITH_N_TREE_BOUND_SYNCHRONIZE_HPP

#include "moonolith_bound_synchronize.hpp"
#include "moonolith_node.hpp"

#include <ostream>

namespace moonolith {

    template<class Tree>
    class NTreeBoundSynchronize : public BoundSynchronize<typename Tree::Traits> {
    public:
        typedef typename Tree::Traits Traits;
        typedef typename Traits::Bound Bound;


        virtual bool has_static_serialsize() const {
            return false;
        }

        virtual bool intersecting(const Integer rank) const {
            return _intersecting[rank];
        }

        virtual void set_intersecting(const Integer rank, const bool value) {
            _intersecting[rank] = value;
        }

        /////////////////////////////////////////////////////////////////////////////////////
        virtual bool read_merge_for(const Integer rank, InputStream &is) {
            CHECK_STREAM_READ_BEGIN("NTreeBoundSynchronize::{write_local|read_merge_for}", is);
            _remoteBound[rank] << is;
            CHECK_STREAM_READ_END("NTreeBoundSynchronize::{write_local|read_merge_for}", is);

            _globalBound += _remoteBound[rank];

            if (_remoteBound[rank].isEmpty() || _localBound.isEmpty()) {
                _intersecting[rank] = false;
                return true;
            }

            _intersecting[rank] = _localBound.intersects(_remoteBound[rank]);
            return true;
        }

        virtual bool write_local(OutputStream &os) const {
            CHECK_STREAM_WRITE_BEGIN("NTreeBoundSynchronize::{write_local|read_merge_for}", os);
            os << _localBound;
            CHECK_STREAM_WRITE_END("NTreeBoundSynchronize::{write_local|read_merge_for}", os);
            return true;
        }

        /////////////////////////////////////////////////////////////////////////////////////

        virtual const Bound &global_bound() const {
            return _globalBound;
        }

        virtual const Bound &remote_bound(const Integer rank) const {
            return _remoteBound[rank];
        }

        virtual void initialize(const Node <Traits> &root, const Integer n_procs) {
            _localBound = root.getBound();
            _globalBound += _localBound;
            _intersecting.resize(n_procs);
            _remoteBound.resize(n_procs);
            std::fill(_intersecting.begin(), _intersecting.end(), false);
        }

        virtual void clear() {
            _localBound.clear();
            _globalBound.clear();
            _intersecting.clear();
        }

        virtual void describe(std::ostream &os) const {
            os << "Intersections on ranks: ";

            for (Integer r = 0; r < _intersecting.size(); ++r) {
                if (_intersecting[r]) {
                    os << r << " ";
                }
            }

            os << "\n";
        }

    private:
        Bound _localBound;
        Bound _globalBound;
        std::vector<bool> _intersecting;
        std::vector<Bound> _remoteBound;
    };
}

#endif //MOONOLITH_N_TREE_BOUND_SYNCHRONIZE_HPP
