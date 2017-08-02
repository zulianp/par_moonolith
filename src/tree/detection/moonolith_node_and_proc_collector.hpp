#ifndef MOONOLITH_NODE_AND_PROC_COLLECTOR_HPP
#define MOONOLITH_NODE_AND_PROC_COLLECTOR_HPP

#include "moonolith_traversal_listener.hpp"
#include "moonolith_synched_describable.hpp"
#include "moonolith_work_table.hpp"

#include <memory>
#include <assert.h>

namespace moonolith {

	template<class Tree>
	class NodeAndProcCollector : public TraversalListener<Tree>, public Visitor<typename Tree::Traits>, public Describable {
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Tree::Node Node;
		typedef typename Tree::Leaf Leaf;
		typedef typename Tree::Branch Branch;
		typedef typename Tree::DataType DataType;

		typedef moonolith::TreeMemory<Traits> TreeMemory;
		typedef moonolith::RemoteNode<Node> RemoteNode;

		virtual ~NodeAndProcCollector() {}
		virtual void entry_added(Tree &tree, Node &node, const RemoteNode &remoteNode, const Integer remoteRank) override
		{
			assert(remoteRank >= 0);

			_remote_node = &remoteNode;
			_remoteRank = remoteRank;

		 _current_work_batch = std::make_shared<WorkBatch>();


			BreadthFirstNavigator<Tree> nav;
			nav.walk(node, *this, tree.memory());

			
			_work->reserve(tree.memory().nNodes());
		 _current_work_batch->setGlobalHandle(node.global_handle());
		 _current_work_batch->set_owner_rank(_ownerRank);
			_work->addBatch(node.handle(), remoteRank, _current_work_batch);


			_remote_node = NULL; 
			_remoteRank = -1;
		}

		virtual void add_local_entry(Tree &tree, Node &node)
		{
            if(node.isEmpty()) return;

            auto batch = std::make_shared<WorkBatch>();
            batch->setGlobalHandle(node.global_handle());
            batch->set_owner_rank(_ownerRank);
            batch->insert(node.data_begin(), node.data_end());
            _work->addBatch(node.handle(), _ownerRank, batch);
		}

		virtual void traversal_terminated() override {}

		inline Integer remote_rank() const
		{
			assert(_remoteRank >= 0);
			return _remoteRank;
		}

		void collect_data(Node &node, TreeMemory &memory)
		{
			memory.each(node.handle(), [&node, this](const DataHandle &handle, DataType &data)
			{
				if(_remote_node->match(data)) {
					this- _current_work_batch->insert(handle);
				}
			}
			);
		}

		NavigatorOption visit(Leaf &leaf, TreeMemory &memory) override
		{
			if(leaf.isEmpty()) {
				return CONTINUE;
			}

			if(!_remote_node->match(leaf)) {
				return CONTINUE;
			}
			collect_data(leaf, memory);

			return CONTINUE;
		}

		NavigatorOption visit(Branch &branch, TreeMemory &memory) override
		{
			if(!_remote_node->match(branch)) {
				return SKIP_SUBTREE;
			}

			collect_data(branch, memory);
			return CONTINUE;
		}

		NodeAndProcCollector(const std::shared_ptr<WorkTable> &work)
		: _remote_node(NULL), _remoteRank(-1), _work(work)
		{}

		void set_owner_rank(const Integer ownerRank)
		{
			_ownerRank = ownerRank;
		}

		void set_remote_rank(const Integer rank)
		{
			_remoteRank = rank;
		}

		void describe(std::ostream &os) const
		{
			os << "Collecting for rank " << _remoteRank << "\n";
		}

	private:
		const RemoteNode * _remote_node;
		Integer _remoteRank;
		Integer _ownerRank;
		std::shared_ptr<WorkBatch> _current_work_batch;
		std::shared_ptr<WorkTable> _work;
	};
}


#endif //MOONOLITH_NODE_AND_PROC_COLLECTOR_HPP

