#ifndef CUTLIBPP_BREADTH_FIRST_NAVIGATOR_H
#define CUTLIBPP_BREADTH_FIRST_NAVIGATOR_H

#include <deque>
#include "cutk_SharedPtr.hpp"

#include "cutlibpp_Base.hpp"
#include "cutlibpp_ForwardDeclarations.hpp"
#include "cutlibpp_Navigator.hpp"
#include "cutlibpp_NavigatorOption.hpp"
#include "cutlibpp_Mutator.hpp"


namespace cutlibpp {

	template <class Tree>
	class BreadthFirstNavigator : public Navigator<Tree>, public cutk::VerboseObject {
	private:
		typedef Navigator<Tree> super;

	public:
		typedef typename Tree::Traits Traits;	

		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Branch<Traits> Branch;
		typedef cutlibpp::Root<Traits> Root;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::Visitor<Traits> Visitor;
		typedef cutlibpp::TreeMemory<Traits> TreeMemory;

	private:
		std::deque<NodeHandle> _nodes;
		Visitor * _visitor;
		// Tree * _tree;
	public:
		using Navigator<Tree>::walk;


		bool walk(Tree &tree, Visitor &visitor)
		{
			this->_visitor = &visitor;

			if(!tree.isVisitable()) {
				if(!tree.makeVisitable()) {
					//tree is either empty or there is a bug
					CUTK_ASSERT(false);
					return false;
				}
			}

			CUTK_ASSERT( this->_visitor != NULL ); 
			tree.rootAccept(*this);
			return true;
		}

		NavigatorOption walk(Node &node, Visitor &visitor, TreeMemory &memory) 
		{
			if(node.isLeaf()) {
				return walk(static_cast<Leaf &>(node), visitor, memory);
			}

			if(node.isRoot()) {
				return walk(static_cast<Root &>(node), visitor, memory);
			}

			CUTK_ASSERT(node.isBranch());
			return walk(static_cast<Branch &>(node), visitor, memory);
		}

		NavigatorOption walk(Branch &branch, Visitor &visitor, TreeMemory &memory) 
		{
			this->_visitor = &visitor;

			NavigatorOption opt =  branch.accept(*this, memory);
			if(CONTINUE == opt) {
				return iterate(memory);
			} else {
				return opt;
			}
		}

		NavigatorOption walk(Leaf &leaf, Visitor &visitor, TreeMemory &memory) 
		{
			this->_visitor = &visitor;
			return leaf.accept(*this, memory);
		}

		BreadthFirstNavigator()
		: _nodes(), _visitor(NULL)
		{ }


		inline bool canRefine(Leaf &leaf, TreeMemory &memory) const
		{
			cutk::shared_ptr< Mutator<Traits> > canRefine = memory.mutatorFactory()->newCanRefine();
			leaf.accept(*canRefine, memory);
			return canRefine->success();
		}


		NavigatorOption visit(Leaf &leaf, TreeMemory &memory) {		
			NavigatorOption opt = _visitor->visit(leaf, memory);
			if(REFINE == opt) {
				//begin new 
				cutk::shared_ptr<Node> parent = memory.getNode(leaf.getParent());

				cutk::shared_ptr< Mutator<Traits> > refine = memory.mutatorFactory()->newRefine();

				const NodeHandle handle = leaf.getHandle();

				leaf.accept(*refine, memory);
				cutk::shared_ptr<Node> refined = memory.getNode(handle);

				if(refine->success()) {
					CUTK_ASSERT(!refined->isLeaf());
					return refined->accept(*this, memory);
				} else {
					CUTK_ASSERT(!canRefine(leaf, memory));
					return CONTINUE;
				}
				//end new
			}
			return opt;
		}


		NavigatorOption visit(Branch &branch, TreeMemory &memory) {
			if(!branch.isRoot()) {
				switch ( _visitor->visit(branch, memory) ) {
					case STOP:
					return STOP;
					case SKIP_SUBTREE:
					return CONTINUE;
					case SKIP_SAME_LEVEL_NODES:
					_nodes.clear();
					break;
					case SKIP_SIBLINGS:
					removeSiblingsFromQueue(branch, memory);
					break;
					case NODE_SELECTION:
					_nodes.clear();
					_nodes.push_back(branch.childAt(_visitor->selection()));
					return CONTINUE;
				default: //CONTINUE
				break;
			}
		}

		pushNextNodes(branch.begin(), branch.end());

		return CONTINUE;
	}

		template< class NodeIter >
	inline void pushNextNodes(const NodeIter &begin, const NodeIter &end)
	{
		for (NodeIter it = begin; it != end; ++it) {
			_nodes.push_back(*it);
		}
	}



	NavigatorOption visit(Root &root, TreeMemory &memory) {
		_nodes.clear();

		NavigatorOption opt = _visitor->visit(root, memory);
		if(!root.isVisitable()) {
			return STOP;
		}

		if(STOP == opt || SKIP_SUBTREE == opt) {
			return STOP;
		}

		opt = visit(static_cast<Branch &>(root), memory);

		if(STOP == opt || SKIP_SUBTREE == opt) {
			return STOP;
		}

		return iterate(memory);
	}


		// ---------------------------------------------------- ITERATE THROUGH THE TREE METHODS --------------------------------------- //

	NavigatorOption iterate(TreeMemory &memory)
	{
		while(!_nodes.empty()) {
			cutk::shared_ptr<Node> node = memory.getNode(_nodes.front());
			_nodes.pop_front();
			const NavigatorOption opt = node->accept(*this, memory);	

			switch (opt) {
				case STOP:
				return STOP;
				case SKIP_SAME_LEVEL_NODES:
				return STOP;
				case SKIP_SIBLINGS:
				removeSiblingsFromQueue(*node, memory);
				break;                    
				default: //CONTINUE
				break;
			}
		}

		return STOP;
	}

	void removeSiblingsFromQueue(const Node &node, TreeMemory &memory) {
		while(!_nodes.empty()) {
			cutk::shared_ptr<Node> temp = memory.getNode(_nodes.front());
			if(temp->getParent().id() == node.getParent().id()) {
				_nodes.pop_front();
			} else {
				return;
			}
		}
	}
};

}


#endif //CUTLIBPP_BREADTH_FIRST_NAVIGATOR_H
