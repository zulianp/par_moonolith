#ifndef CUTLIBPP_N_TREE_BOUND_SYNCHRONIZE_H
#define CUTLIBPP_N_TREE_BOUND_SYNCHRONIZE_H

#include "cutlibpp_BoundSynchronize.hpp"
#include "cutlibpp_Node.hpp"

namespace cutlibpp {
    template<class Tree>
    class NTreeBoundSynchronize : public BoundSynchronize<typename Tree::Traits> {
    public:
        typedef typename Tree::Traits Traits;
        typedef typename Traits::Bound Bound;


        virtual bool hasStaticSerialSize() const {
            return false;
        }

        virtual bool intersecting(const SizeType rank) const {
            return _intersecting[rank];
        }

        virtual void setIntersecting(const SizeType rank, const bool value) {
            _intersecting[rank] = value;
        }

        /////////////////////////////////////////////////////////////////////////////////////
        virtual bool readMergeFor(const SizeType rank, cutk::InputStream &is) {
            CHECK_STREAM_READ_BEGIN("NTreeBoundSynchronize::{writeLocal|readMergeFor}", is);
            _remoteBound[rank] << is;
            CHECK_STREAM_READ_END("NTreeBoundSynchronize::{writeLocal|readMergeFor}", is);

            _globalBound += _remoteBound[rank];

            if (_remoteBound[rank].isEmpty() || _localBound.isEmpty()) {
                _intersecting[rank] = false;
                return true;
            }

            _intersecting[rank] = _localBound.intersects(_remoteBound[rank]);
            return true;
        }

        virtual bool writeLocal(cutk::OutputStream &os) const {
            CHECK_STREAM_WRITE_BEGIN("NTreeBoundSynchronize::{writeLocal|readMergeFor}", os);
            os << _localBound;
            CHECK_STREAM_WRITE_END("NTreeBoundSynchronize::{writeLocal|readMergeFor}", os);
            return true;
        }

        /////////////////////////////////////////////////////////////////////////////////////

        virtual const Bound &getGlobalBound() const {
            return _globalBound;
        }

        virtual const Bound &getRemoteBound(const SizeType rank) const {
            return _remoteBound[rank];
        }

        virtual void initialize(const Node <Traits> &root, const SizeType nProcs) {
            _localBound = root.getBound();
            _globalBound += _localBound;
            _intersecting.resize(nProcs);
            _remoteBound.resize(nProcs);
            _intersecting.allSet(false);
        }

        virtual void clear() {
            _localBound.clear();
            _globalBound.clear();
            _intersecting.clear();
        }


        virtual void describe(std::ostream &os) const {
            os << "Intersections on ranks: ";

            for (SizeType r = 0; r < _intersecting.size(); ++r) {
                if (_intersecting[r]) {
                    os << r << " ";
                }
            }

            os << "\n";
        }

    private:
        Bound _localBound;
        Bound _globalBound;
        express::Array<bool> _intersecting;
        express::Array<Bound> _remoteBound;

    };
}


#endif //CUTLIBPP_N_TREE_BOUND_SYNCHRONIZE_H

