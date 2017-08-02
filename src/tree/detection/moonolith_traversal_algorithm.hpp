#ifndef MOONOLITH_TRAVERSAL_ALGORITHM_HPP
#define MOONOLITH_TRAVERSAL_ALGORITHM_HPP

#include "moonolith_forward_declarations.hpp"
#include "moonolith_remote)node.hpp"
#include "moonolith_traversal_listener.hpp"

#include <deque>
#include <list>
#include <memorY>

namespace moonolith {

	template<class Tree>
	class TraversalAlgorithm : public Visitor<typename Tree::Traits> {
	public:
		
		typedef typename Tree::Traits Traits;
		typedef typename Traits::DataType DataType;
		typedef typename Traits::Bound Bound;
		typedef moonolith::Node<Traits> Node;
		typedef moonolith::Branch<Traits> Branch;
		typedef moonolith::Leaf<Traits> Leaf;
		typedef moonolith::Root<Traits> Root;
		typedef moonolith::TreeMemory<Traits> TreeMemory;
		typedef moonolith::RemoteNode<Node> RemoteNode;

	private:
		typedef typename std::deque<NodeHandle>::const_iterator NodeIter;
		typedef typename std::deque< std::shared_ptr<RemoteNode> >::const_iterator RemoteNodeIter;
	

	public:

		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		/////////////////////////////////////////////// User control methods ///////////////////////////////////////////////

		void add_listener(const std::shared_ptr< TraversalListener<Tree> > &listener)
		{
			_listeners.push_back(listener);
		}

		template<class Iterator>
		void add_listeners(const Iterator &begin, const Iterator &end)
		{
			_listeners.insert(_listeners.end(), begin, end);
		}

		void clear_listeners()
		{
			_listeners.clear();
		}

		void fire_entry_added(Node &node, RemoteNode &remoteNode)
		{
			for(auto &l : _listeners) {
				l->entry_added(_tree, node, remoteNode, getRank());
			}
		}

		void fire_traversal_terminated()
		{
			for(auto &l : _listeners) {
				l->traversalTerminated();
			}
		}

		inline std::shared_ptr<RemoteNode> new_remote_node() const
		{
			return _tree.memory().mutator_factory()->new_remote_node();
		}


		void read_meta(InputStream &)
		{

		}

		void write_meta(OutputStream &) const
		{

		}

		virtual bool terminated() const
		{
			return _localQueue.empty();
		}

		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		/////////////////////////////////////////////////// Basic control methods /////////////////////////////////////////


		inline bool can_continue_search(const Node &node, const RemoteNode &remoteNode) const
		{
			return  _tree.can_refine_search_from(node.handle()) && remoteNode.can_refine_search();

		}

		inline bool must_add_to_lookup_table(const Node &node, const RemoteNode &remoteNode) const
		{
			return !( node.empty() || remoteNode.empty() );
		}

		inline bool not_related(const Node &node, const RemoteNode &remoteNode) const
		{
			return ( node.empty() || remoteNode.empty() );
		}

		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		/////////////////////////////////////////////////// Algorithm methods /////////////////////////////////////////

		void read_next_level(InputStream &is)
		{
			CHECK_STREAM_READ_BEGIN("TraversalAlgorithm", is);

			read_meta(is);
			Integer nNodes;
			is >> nNodes;
			_remoteQueue.clear();
			for(Integer i = 0; i < nNodes; ++i) {
				std::shared_ptr<RemoteNode> node = new_remote_node();
				is >> *node;
				_remoteQueue.push_back(node);
			}

			CHECK_STREAM_READ_END("TraversalAlgorithm", is);
		}

		NavigatorOption visit(Branch &branch, TreeMemory &memory) override
		{			
			Integer nAdded = _localQueue.size();
			for(typename Branch::NodeIter nIt = branch.begin(); nIt != branch.end(); ++nIt) {
				_localQueue.push_back(*nIt);
				assert(nIt->id() < memory.nNodes());
			}

			nAdded = _localQueue.size() - nAdded;
			return CONTINUE;
		}

		NavigatorOption visit(Leaf &leaf, TreeMemory &memory) override
		{
			const NodeHandle handle = leaf.handle();
			if(_tree.refine(handle)) {
				assert(_tree.node(handle)->isBranch());
				return _tree.node(handle)->accept(*this, memory);
			}
			
			return SKIP_SUBTREE;
		} 

		NavigatorOption visit(Root &root, TreeMemory &memory) override
		{
			return visit(static_cast<Branch &>(root), memory);
		} 

		void processLevel()
		{
			assert( _localQueue.empty() == _remoteQueue.empty() );

			if(_localQueue.empty() || _remoteQueue.empty()) {
				return;
			}
			
	 		const Integer level = _tree.node(_localQueue.front())->level();
		
			MOONOLITH_DEBUG( Integer nVisited = 0 );
						
			NodeIter localIt = _localQueue.begin();
			RemoteNodeIter remoteIt = _remoteQueue.begin();

			std::list<NodeHandle> toVisit;

			for(;localIt != _localQueue.end() &&
				 remoteIt != _remoteQueue.end();
				++localIt, ++remoteIt) {


				NodeHandle handle = *localIt;
				std::shared_ptr<Node> node = _tree.node(handle);
				std::shared_ptr<RemoteNode> remoteNode = *remoteIt;

				assert(handle.id() == node->handle().id());
				assert(node->level() == level);
				MOONOLITH_DEBUG( ++nVisited );

				if( not_related(*node, *remoteNode)) {
					//pruning path for node's subtree
				} else if( remoteNode->match(*node) ) {
					//If local node and remote match we visit if it is a leaf 
					if( can_continue_search(*node, *remoteNode) ) { 
						toVisit.push_back(handle);
						//is a branch or can be refined
					} else if(must_add_to_lookup_table(*node, *remoteNode)) {
						//adding binding to look up table
						_lookUpTable->addEntryFor(handle, getRank(), remoteNode->handle());
						fire_entry_added(*node, *remoteNode);
					}
				}
			}

			assert(nVisited == Integer(_remoteQueue.size()));

			for(std::list<NodeHandle>::const_iterator it = toVisit.begin(); it != toVisit.end(); ++it) {
				NodeHandle handle = *it;
				std::shared_ptr<Node> node = _tree.node(handle);
				if( node->accept(*this, _tree.memory()) != CONTINUE ) { assert(false); }
			}

			//clean-up
			toVisit.clear();
			//remove the current level nodes
			_remoteQueue.clear();

			while(!_localQueue.empty()) {
				NodeHandle handle = _localQueue.front();
				std::shared_ptr<Node> node = _tree.node(handle);

				if(node->level() != level) {
					break;
				}

				_localQueue.pop_front();
			}

			if(terminated()) {
				fire_traversal_terminated();
			}
		}

		Integer count_nodes_in_local_queue_at_current_level() const
		{
			std::shared_ptr<Node> node = _tree.node( _localQueue.front() );
			const Integer level = node->level();

			Integer nNodes = 0;
			for(NodeIter it = _localQueue.begin(); it != _localQueue.end(); ++it) {
				node = _tree.node(*it);

				if(level != node->level()) {
					break;
				}

				++nNodes;
			}

			return nNodes;
		}
		
		
		void print_queue()
		{
			for(NodeIter it = _localQueue.begin(); it != _localQueue.end(); ++it) {
				express::Express::Instance().logger().os() << it->id() << " ";
			}

				express::Express::Instance().logger().os() << std::endl;
				express::Express::Instance().logger().os() << std::flush;
		}

		void write_next_level(cutk::OutputStream &os) const
		{
			CHECK_STREAM_WRITE_BEGIN("TraversalAlgorithm", os);

			write_meta(os);

			if(_localQueue.empty()) {
				std::cout << "Local queue is empty" << std::endl;
				return;
			}

			const Integer nNodes = count_nodes_in_local_queue_at_current_level();
			os << nNodes;

			const Integer level = _tree.node(_localQueue.front())->level();
			for(NodeIter it = _localQueue.begin(); it != _localQueue.end(); ++it) {
				const NodeHandle handle = *it;
				const std::shared_ptr<Node> node = _tree.node(handle);

				if(level != node->level()) {
					break;
				}

				std::shared_ptr<RemoteNode> remoteNode = this->new_remote_node();
				remoteNode->initialize(*node,  _tree.can_refine_search_from(node->handle()));
				os << *remoteNode;
			}

			CHECK_STREAM_WRITE_END("TraversalAlgorithm", os);
		}

		inline Integer getRank() const
		{
			return _rank;
		}

		TraversalAlgorithm(Tree &tree, const Integer rank, const std::shared_ptr<LookUpTable> &lookUpTable)
		: _tree(tree), _rank(rank), _lookUpTable(lookUpTable)
		{
			_tree.rootAccept(*this);
		}

	

	private:

		Tree &_tree;
		Integer _rank;
		std::shared_ptr<LookUpTable> _lookUpTable;

		std::deque<NodeHandle> _localQueue;
		std::deque< std::shared_ptr<RemoteNode> > _remoteQueue;


		std::vector< std::shared_ptr< TraversalListener<Tree> > > _listeners;

	};
	
}

#endif //MOONOLITH_TRAVERSAL_ALGORITHM_HPP
