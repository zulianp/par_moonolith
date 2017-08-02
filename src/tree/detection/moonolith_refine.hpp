
#ifndef MOONOLITH_REFINE_HPP
#define MOONOLITH_REFINE_HPP

#include "moonolith_mutator.hpp"

#include <memory>
#include <iostream>
#include <assert.h>

namespace moonolith {

	template <class Tree>
	class Refine : public Mutator<typename Tree::Traits> {
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Traits::DataType DataType;

		typedef moonolith::Node<Traits> Node;
		typedef moonolith::Branch<Traits> Branch;
		typedef moonolith::Root<Traits> Root;
		typedef moonolith::Leaf<Traits> Leaf;
		typedef moonolith::Visitor<Traits> Visitor;
		typedef moonolith::TreeMemory<Traits> TreeMemory;

		Refine()
			:  
			//_node(NULL), 
			_success(false)
		{}


		inline bool success() const { return _success; }


		virtual NavigatorOption visit(Leaf &leaf, TreeMemory &memory) override { 
			CUTK_UNUSED(memory);
			if(!branch_leaf(leaf, memory)) {
				return SKIP_SUBTREE;
			}

			_success = true;
			return CONTINUE;
		}

		virtual NavigatorOption visit(Branch &branch, TreeMemory &memory) override {
			if(!branch.isVisitable()) {
				if(!make_branch(branch, memory)) {
					std::cerr << "[Warning] not able to make_branch in Refine. SKIP_SUBTREE is returned\n" << std::endl;
					//should never happen
					CUTK_ASSERT(false);
					return SKIP_SUBTREE;
				}				
			}

			_success = true;
			return SKIP_SUBTREE;
		}

		virtual NavigatorOption visit(Root &root, TreeMemory &memory) override {
			if(!root.isVisitable()) {
				if(!make_root(root, memory)) {
					std::cerr << "[Error] not able to make_root in Refine. STOP is returned\n" << std::endl;
					//should never happen
					CUTK_ASSERT(false);
					return STOP;
				}
			}

			_success = true;
			return SKIP_SUBTREE;
		}

		bool can_refine(Leaf &leaf, TreeMemory &memory) 
		{
			if(leaf.isEmpty()) return false;
			cutk::shared_ptr< Mutator<Traits> > mCanRefine = memory.mutatorFactory()->newCanRefine();
			leaf.accept(*mCanRefine, memory);
			return mCanRefine->success();
		}

		bool branch_leaf(Leaf &leaf, TreeMemory &memory)
		{
			if(!can_refine(leaf, memory)) {
				return false;
			}
			
			NodeHandle handle = leaf.getHandle();


			CUTK_ASSERT(  memory.getNode( leaf.getParent() ) );

			cutk::shared_ptr<Branch> newBranch = new_branch_from(leaf, memory);
			CUTK_ASSERT(newBranch);

			if(!newBranch) return false;

			CUTK_ASSERT( newBranch->getLevel() == leaf.getLevel() );
			leaf.clear();
			memory.setNode(handle, newBranch);
			return true;
		}

		virtual cutk::shared_ptr<Branch> new_branch_from(Leaf &leaf, TreeMemory &memory) const
		{
			cutk::shared_ptr<Branch> branch = memory.new_branch_from(leaf);
			bool ok = this->make_branch(*branch, memory);
			CUTK_ASSERT(ok);
			//subclass must set the globalHandle in make_branch
			CUTK_ASSERT( !branch->getGlobalHandle().isNull() );

			if(!ok) return NULL;

			ok = insert_all(leaf.dataBegin(), leaf.dataEnd(), *branch, memory);
			
			CUTK_ASSERT(ok);
			return branch;
		}

		/**
		 * @brief use memory.newLeafFor(branch) to allocate the new leaf and call @a make_leaf yourself on the newly created leaf.
		 * this method requires you to set the globalHandle which has to be uniquely identifiable in all procs. If the node has aliases
		 * all aliases have to have the same global id in the handle
		 */
		virtual bool make_branch(Branch &branch, TreeMemory &memory) const = 0;

		/**
		 * @brief yourself on the newly created leaf in @a make_branch
		 * this method requires you to set the globalHandle which has to be uniquely identifiable in all procs. If the node has aliases
		 * all aliases have to have the same global id in the handle
		 */
		virtual bool make_leaf(Leaf &leaf, TreeMemory &memory) const = 0;

		virtual bool make_root(Root &root, TreeMemory &memory) const
		{
			return this->make_branch(root, memory);
		}

		template<class IteratorT>
		bool insert_all(const IteratorT &begin, const IteratorT &end, Branch &branch, TreeMemory &memory) const
		{
			cutk::shared_ptr< NodeNavigator<Traits> > navPtr = memory.mutatorFactory()->newNodeNavigator();
			bool success = true;
			for(IteratorT it = begin; it != end; ++it) {
				const DataHandle handle = *it;
				cutk::shared_ptr< Mutator<Traits> > mutator = memory.mutatorFactory()->newInsert(handle, memory.getData(handle));
				navPtr->walk(branch, *mutator, memory);
				success &= mutator->success();
			}

			return success;
		} 

		inline bool insert(DataType &data, Branch &branch, TreeMemory &memory) {
			cutk::shared_ptr< NodeNavigator<Traits> > navPtr = memory.mutatorFactory().NewNodeNavigator();
			cutk::shared_ptr< Mutator<Traits> > mutator = memory.mutatorFactory().NewInsert(data);
			navPtr->walk(branch, *mutator, memory);
			return mutator->success();
		}


		virtual std::string name() const
		{
			return "Insert";
		}

		private:
//			cutk::shared_ptr<Node> _node;
			bool _success;
	};
} /* moonolith */

#endif // MOONOLITH_REFINE_HPP
