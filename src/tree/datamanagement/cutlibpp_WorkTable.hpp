//
// Created by Patrick Zulian on 20/08/15.
//

#ifndef CUTLIBPP_CUTLIBPP_WORKTABLE_HPP_HPP
#define CUTLIBPP_CUTLIBPP_WORKTABLE_HPP_HPP



#include "cutlibpp_NodeHandle.hpp"
#include "cutlibpp_DataHandle.hpp"
#include "cutk_SharedPtr.hpp"

#include "express_SynchedDescribable.hpp"

#include <set>

namespace cutlibpp {
    class WorkBatch : public cutk::Describable {
    public:
        typedef std::set<DataHandle>::const_iterator ConstIter;

        inline void insert(const DataHandle &handle)
        {
            _handles.insert(handle);
        }

        template <class Iter>
        inline void insert(const Iter &begin, const Iter &end)
        {
            _handles.insert(begin, end);
        }

        inline SizeType nElements() const
        {
            return _handles.size();
        }

        inline void clear()
        {
            _handles.clear();
        }

        inline ConstIter begin() const
        {
            return _handles.begin();
        }

        inline ConstIter end() const
        {
            return _handles.end();
        }

        inline bool empty() const
        {
            return _handles.empty();
        }

        inline void describe(std::ostream &os) const
        {
            os << "Node: " << _node << "\tRank: " << _rank  << ",\tNElements: " << nElements() << ",\tWeight: " << _weight << ",\tWorker: " << _worker;
        }

        inline void setNode(const NodeHandle &node)
        {
            _node = node;
        }

        inline void setRank(const SizeType rank)
        {
            _rank = rank;
        }

        inline SizeType getRank() const
        {
            return _rank;
        }

        inline NodeHandle getNode() const
        {
            return _node;
        }

        void setWorker(const SizeType worker)
        {
            _worker = worker;
        }

        void setWeight(const SizeType weight)
        {
            _weight  = weight;
        }


        void setGlobalHandle(const NodeHandle &globalHandle)
        {
            _globalHandle = globalHandle;
        }

        NodeHandle getGlobalHandle() const
        {
            return _globalHandle;
        }

        inline SizeType getWorker()
        {
            return _worker;
        }

        WorkBatch()
                : _node(-1), _globalHandle(-1), _rank(-1), _ownerRank(-1), _weight(-1), _worker(-1)
        {}

        inline void setOwnerRank(const SizeType ownerRank)
        {
            _ownerRank = ownerRank;
        }

        inline SizeType getOwnerRank() const
        {
            return _ownerRank;
        }

    private:
        NodeHandle _node;
        NodeHandle _globalHandle;
        SizeType _rank;
        SizeType _ownerRank;
        SizeType _weight;
        SizeType _worker;
        std::set<DataHandle> _handles;
    };

    class WorkTable : public express::SynchedDescribable {
    public:
        typedef express::Array<cutk::shared_ptr<WorkBatch>, express::Resizable> WorkArray;

        inline void addBatch(const NodeHandle &handle, const SizeType rank, const cutk::shared_ptr<WorkBatch> &batch)
        {
            batch->setNode(handle);
            batch->setRank(rank);
            _work.push_back(batch);
        }

        inline void describe(std::ostream &os) const
        {
            for(SizeType i = 0; i < _work.size(); ++i) {
                // if(_work[i]->empty()) continue;
                _work[i]->describe(os);
                os << "\n";
            }
        }

        inline void reserve(const SizeType n)
        {
            if(_work.capacity() < n) _work.reserve(n);
        }

        inline const WorkArray &work() const
        {
            return _work;
        }

        inline WorkArray &work()
        {
            return _work;
        }

    private:
        class Comparator {
        public:
            typedef std::make_unsigned<SizeType>::type Unsigned;
            inline bool operator()(const cutk::shared_ptr<WorkBatch> &left, const cutk::shared_ptr<WorkBatch> &right)
            {
                auto l = left->getGlobalHandle();
                auto r = right->getGlobalHandle();
                if(l < r) return true;
                if(r < l) return false;
                return left->getRank() < right->getRank();
            }
        };

    public:

        template<class TreeT>
        inline void sortWork(const TreeT &tree)
        {
            const SizeType depth = tree.memory().stats().getNLevels();
            auto hash = tree.memory().mutatorFactory()->newHash();
            for(auto w : _work) {
                const SizeType id = hash->flattenedHash(*tree.getNode(w->getNode()), tree.memory());
                w->setGlobalHandle(id);
            }

            using std::sort;
            sort(_work.begin(), _work.end(), Comparator());

            // express::Communicator comm;
            // if(comm.isRoot()) {
            // 	for(auto w : _work) {
            // 		auto node = tree.getNode(w->getNode());
            // 		SizeType id = w->getGlobalHandle();
            // 		geom::plot(node->getBound().staticBound(), "aabb/" + cutk::ToString(id));
            // 	}
            // }
        }

        WorkArray _work;
    };

}

#endif //CUTLIBPP_CUTLIBPP_WORKTABLE_HPP_HPP
