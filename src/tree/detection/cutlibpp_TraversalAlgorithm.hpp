#ifndef CUTLIBPP_TRAVERSAL_ALGORITHM_H
#define CUTLIBPP_TRAVERSAL_ALGORITHM_H 


#include "cutk_SharedPtr.hpp"

#include "ParallelExpress.hpp"

#include "cutlibpp_Base.hpp"
#include "cutlibpp_ForwardDeclarations.hpp"
#include "cutlibpp_RemoteNode.hpp"
#include "cutlibpp_TraversalListener.hpp"

#include <deque>
#include <list>

namespace cutlibpp {

	template<class Tree>
	class TraversalAlgorithm : public Visitor<typename Tree::Traits> {
	public:
		
		typedef typename Tree::Traits Traits;
		typedef typename Traits::DataType DataType;
		typedef typename Traits::Bound Bound;
		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Branch<Traits> Branch;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::Root<Traits> Root;
		typedef cutlibpp::TreeMemory<Traits> TreeMemory;
		typedef cutlibpp::RemoteNode<Node> RemoteNode;

	private:
		typedef typename std::deque<NodeHandle>::const_iterator NodeIter;
		typedef typename std::deque< cutk::shared_ptr<RemoteNode> >::const_iterator RemoteNodeIter;
	

	public:

		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		/////////////////////////////////////////////// User control methods ///////////////////////////////////////////////

		void addListener(const cutk::shared_ptr< TraversalListener<Tree> > &listener)
		{
			_listeners.push_back(listener);
		}

		template<class Iterator>
		void addListeners(const Iterator &begin, const Iterator &end)
		{
			_listeners.insert(_listeners.end(), begin, end);
		}

		void clearListeners()
		{
			_listeners.clear();
		}

		void fireEntryAdded(Node &node, RemoteNode &remoteNode)
		{
			for(auto &l : _listeners) {
				l->entryAdded(_tree, node, remoteNode, getRank());
			}
		}

		void fireTraversalTerminated()
		{
			for(auto &l : _listeners) {
				l->traversalTerminated();
			}
		}

		inline cutk::shared_ptr<RemoteNode> newRemoteNode() const
		{
			return _tree.memory().mutatorFactory()->newRemoteNode();
		}


		void readMeta(cutk::InputStream &is)
		{
			CUTK_UNUSED(is);
		}

		void writeMeta(cutk::OutputStream &os) const
		{
			CUTK_UNUSED(os);
		}

		virtual bool terminated() const
		{
			return _localQueue.empty();
		}

		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		/////////////////////////////////////////////////// Basic control methods /////////////////////////////////////////


		inline bool canContinueSearch(const Node &node, const RemoteNode &remoteNode) const
		{
			return  _tree.canRefineSearchFrom(node.getHandle()) && remoteNode.canRefineSearch();

		}

		inline bool mustAddToLookUpTable(const Node &node, const RemoteNode &remoteNode) const
		{
			return !( node.isEmpty() || remoteNode.isEmpty() );
		}

		inline bool notRelated(const Node &node, const RemoteNode &remoteNode) const
		{
			return ( node.isEmpty() || remoteNode.isEmpty() );
		}

		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		///////////////////////////////////////////////////////// ///////////////////////////////////////////////////////// 
		/////////////////////////////////////////////////// Algorithm methods /////////////////////////////////////////

		void readNextLevel(cutk::InputStream &is)
		{
			CHECK_STREAM_READ_BEGIN("TraversalAlgorithm", is);

			readMeta(is);
			SizeType nNodes;
			is >> nNodes;
			_remoteQueue.clear();
			for(SizeType i = 0; i < nNodes; ++i) {
				cutk::shared_ptr<RemoteNode> node = newRemoteNode();
				is >> *node;
				_remoteQueue.push_back(node);
			}

			CHECK_STREAM_READ_END("TraversalAlgorithm", is);
		}

		NavigatorOption visit(Branch &branch, TreeMemory &memory)
		{
			CUTK_UNUSED(memory);
			
			SizeType nAdded = _localQueue.size();
			for(typename Branch::NodeIter nIt = branch.begin(); nIt != branch.end(); ++nIt) {
//				express::Express::Instance().logger().os() << nIt->id() << std::endl;
				_localQueue.push_back(*nIt);
				CUTK_ASSERT(nIt->id() < memory.nNodes());
			}

			nAdded = _localQueue.size() - nAdded;
//			express::Express::Instance().logger().os() << "nAdded: " << nAdded << std::endl;

			return CONTINUE;
		}

		NavigatorOption visit(Leaf &leaf, TreeMemory &memory)
		{
			const NodeHandle handle = leaf.getHandle();
			if(_tree.refine(handle)) {
				CUTK_ASSERT(_tree.getNode(handle)->isBranch());
				return _tree.getNode(handle)->accept(*this, memory);
			}
			
			return SKIP_SUBTREE;
		} 

		NavigatorOption visit(Root &root, TreeMemory &memory)
		{
			return visit(static_cast<Branch &>(root), memory);
		} 

		void processLevel()
		{
			using express::Express;

			CUTK_ASSERT( _localQueue.empty() == _remoteQueue.empty() );
			if(_localQueue.empty() || _remoteQueue.empty()) {
				return;
			}
			
			//compare queues and fill queue with next level nodes
//			Express::Instance().logger().os() << "traversal: " << _rank << " queue sizes local: " << _localQueue.size() << " remote: " << _remoteQueue.size() << std::endl;

	 		const SizeType level = _tree.getNode(_localQueue.front())->getLevel();
		
			CUTK_DEBUG( SizeType nVisited = 0 );
			
			// printQueue();
			
			NodeIter localIt = _localQueue.begin();
			RemoteNodeIter remoteIt = _remoteQueue.begin();

			std::list<NodeHandle> toVisit;

			for(;localIt != _localQueue.end() &&
				 remoteIt != _remoteQueue.end();
				++localIt, ++remoteIt) {


				NodeHandle handle = *localIt;
				cutk::shared_ptr<Node> node = _tree.getNode(handle);
				cutk::shared_ptr<RemoteNode> remoteNode = *remoteIt;

				CUTK_ASSERT(handle.id() == node->getHandle().id());
				CUTK_ASSERT(node->getLevel() == level);
				CUTK_DEBUG( ++nVisited );

				if( notRelated(*node, *remoteNode)) {
					//pruning path for node's subtree
				} else if( remoteNode->match(*node) ) {
					//If local node and remote match we visit if it is a leaf 
					if( canContinueSearch(*node, *remoteNode) ) { 
						toVisit.push_back(handle);
						//is a branch or can be refined
					} else if(mustAddToLookUpTable(*node, *remoteNode)) {
						//adding binding to look up table
						_lookUpTable->addEntryFor(handle, getRank(), remoteNode->getHandle());
						fireEntryAdded(*node, *remoteNode);
					}
				}
			}

			CUTK_ASSERT(nVisited == SizeType(_remoteQueue.size()));

			for(std::list<NodeHandle>::const_iterator it = toVisit.begin(); it != toVisit.end(); ++it) {
				NodeHandle handle = *it;
				cutk::shared_ptr<Node> node = _tree.getNode(handle);
				if( node->accept(*this, _tree.memory()) != CONTINUE ) { CUTK_ASSERT(false); }
			}

			//clean-up
			toVisit.clear();
			//remove the current level nodes
			_remoteQueue.clear();

			while(!_localQueue.empty()) {
				NodeHandle handle = _localQueue.front();
				cutk::shared_ptr<Node> node = _tree.getNode(handle);

				if(node->getLevel() != level) {
					break;
				}

				_localQueue.pop_front();
			}

			if(terminated()) {
				fireTraversalTerminated();
			}
		}

		SizeType countNodesInLocaQueueAtCurrentLevel() const
		{
			cutk::shared_ptr<Node> node = _tree.getNode( _localQueue.front() );
			const SizeType level = node->getLevel();

			SizeType nNodes = 0;
			for(NodeIter it = _localQueue.begin(); it != _localQueue.end(); ++it) {
				node = _tree.getNode(*it);

				if(level != node->getLevel()) {
					break;
				}

				++nNodes;
			}

			return nNodes;
		}
		
		
		void printQueue()
		{
			for(NodeIter it = _localQueue.begin(); it != _localQueue.end(); ++it) {
				express::Express::Instance().logger().os() << it->id() << " ";
			}

				express::Express::Instance().logger().os() << std::endl;
				express::Express::Instance().logger().os() << std::flush;
		}

		void writeNextLevel(cutk::OutputStream &os) const
		{
			CHECK_STREAM_WRITE_BEGIN("TraversalAlgorithm", os);

			writeMeta(os);

			if(_localQueue.empty()) {
				std::cout << "Local queue is empty" << std::endl;
				return;
			}

			const SizeType nNodes = countNodesInLocaQueueAtCurrentLevel();
			os << nNodes;

			const SizeType level = _tree.getNode(_localQueue.front())->getLevel();
			for(NodeIter it = _localQueue.begin(); it != _localQueue.end(); ++it) {
				const NodeHandle handle = *it;
				const cutk::shared_ptr<Node> node = _tree.getNode(handle);

				if(level != node->getLevel()) {
					break;
				}

				cutk::shared_ptr<RemoteNode> remoteNode = this->newRemoteNode();
				remoteNode->initialize(*node,  _tree.canRefineSearchFrom(node->getHandle()));
				os << *remoteNode;
			}

			CHECK_STREAM_WRITE_END("TraversalAlgorithm", os);
		}

		inline SizeType getRank() const
		{
			return _rank;
		}

		TraversalAlgorithm(Tree &tree, const SizeType rank, const cutk::shared_ptr<LookUpTable> &lookUpTable)
		: _tree(tree), _rank(rank), _lookUpTable(lookUpTable)
		{
			_tree.rootAccept(*this);
		}

	

	private:

		Tree &_tree;
		SizeType _rank;
		cutk::shared_ptr<LookUpTable> _lookUpTable;

		std::deque<NodeHandle> _localQueue;
		std::deque< cutk::shared_ptr<RemoteNode> > _remoteQueue;


		std::vector< cutk::shared_ptr< TraversalListener<Tree> > > _listeners;




	};
	
}



#endif //CUTLIBPP_TRAVERSAL_ALGORITHM_H