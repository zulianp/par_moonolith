#ifndef CUTLIBPP_NODE_AND_PROC_COLLECTOR_H
#define CUTLIBPP_NODE_AND_PROC_COLLECTOR_H 

#include "cutlibpp_TraversalListener.hpp"
#include "express_SynchedDescribable.hpp"
#include "cutlibpp_WorkTable.hpp"


namespace cutlibpp {

	template<class Tree>
	class NodeAndProcCollector : public TraversalListener<Tree>, 
	public Visitor<typename Tree::Traits> ,
	public cutk::Describable
	{
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Tree::Node Node;
		typedef typename Tree::Leaf Leaf;
		typedef typename Tree::Branch Branch;
		typedef typename Tree::DataType DataType;

		typedef cutlibpp::TreeMemory<Traits> TreeMemory;
		typedef cutlibpp::RemoteNode<Node> RemoteNode;

		virtual ~NodeAndProcCollector() {}
		virtual void entryAdded(Tree &tree, Node &node, const RemoteNode &remoteNode, const SizeType remoteRank) 
		{
			CUTK_ASSERT(remoteRank >= 0);

			_remoteNode = &remoteNode;
			_remoteRank = remoteRank;

			_currentWorkBatch = cutk::make_shared<WorkBatch>();


			BreadthFirstNavigator<Tree> nav;
			nav.walk(node, *this, tree.memory());

			
			_work->reserve(tree.memory().nNodes());
			_currentWorkBatch->setGlobalHandle(node.getGlobalHandle());
			_currentWorkBatch->setOwnerRank(_ownerRank);
			_work->addBatch(node.getHandle(), remoteRank, _currentWorkBatch);


			_remoteNode = NULL; 
			_remoteRank = -1;
		}

		virtual void addLocalEntry(Tree &tree, Node &node)
		{
            if(node.isEmpty()) return;

            auto batch = cutk::make_shared<WorkBatch>();
            batch->setGlobalHandle(node.getGlobalHandle());
            batch->setOwnerRank(_ownerRank);
            batch->insert(node.dataBegin(), node.dataEnd());
            _work->addBatch(node.getHandle(), _ownerRank, batch);
		}

		virtual void traversalTerminated() {}

		inline SizeType getRemoteRank() const
		{
			CUTK_ASSERT(_remoteRank >= 0);
			return _remoteRank;
		}

		void collectData(Node &node, TreeMemory &memory)
		{
			memory.each(node.getHandle(), [&node, this](const DataHandle &handle, DataType &data)
			{
				if(_remoteNode->match(data)) {
					this->_currentWorkBatch->insert(handle);
				}
			}
			);
		}

		NavigatorOption visit(Leaf &leaf, TreeMemory &memory)
		{
			if(leaf.isEmpty()) {
				return CONTINUE;
			}

			if(!_remoteNode->match(leaf)) {
				return CONTINUE;
			}
			collectData(leaf, memory);

			return CONTINUE;
		}

		NavigatorOption visit(Branch &branch, TreeMemory &memory)
		{
			if(!_remoteNode->match(branch)) {
				return SKIP_SUBTREE;
			}

			collectData(branch, memory);
			return CONTINUE;
		}

		NodeAndProcCollector(const cutk::shared_ptr<WorkTable> &work)
		: _remoteNode(NULL), _remoteRank(-1), _work(work)
		{}

		void setOwnerRank(const SizeType ownerRank)
		{
			_ownerRank = ownerRank;
		}

		void setRemoteRank(const SizeType rank)
		{
			_remoteRank = rank;
		}

		void describe(std::ostream &os) const
		{
			os << "Collecting for rank " << _remoteRank << "\n";
		}


	private:
		const RemoteNode * _remoteNode;
		SizeType _remoteRank;
		SizeType _ownerRank;
		cutk::shared_ptr<WorkBatch> _currentWorkBatch;
		cutk::shared_ptr<WorkTable>  _work;
	};
}


#endif //CUTLIBPP_NODE_AND_PROC_COLLECTOR_H

