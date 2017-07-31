
#ifndef CUTLIBPP_REFINE_H
#define CUTLIBPP_REFINE_H

#include "cutk_SharedPtr.hpp"
#include "cutlibpp_Mutator.hpp"

namespace cutlibpp {

	template <class Tree>
	class Refine : public Mutator<typename Tree::Traits> {
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Traits::DataType DataType;

		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Branch<Traits> Branch;
		typedef cutlibpp::Root<Traits> Root;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::Visitor<Traits> Visitor;
		typedef cutlibpp::TreeMemory<Traits> TreeMemory;

		Refine()
			:  
			//_node(NULL), 
			_success(false)
		{}


		inline bool success() const { return _success; }


		virtual NavigatorOption visit(Leaf &leaf, TreeMemory &memory) { 
			CUTK_UNUSED(memory);
			if(!branchLeaf(leaf, memory)) {
				return SKIP_SUBTREE;
			}

			_success = true;
			return CONTINUE;
		}

		virtual NavigatorOption visit(Branch &branch, TreeMemory &memory) {
			if(!branch.isVisitable()) {
				if(!makeBranch(branch, memory)) {
					std::cerr << "[Warning] not able to makeBranch in Refine. SKIP_SUBTREE is returned\n" << std::endl;
					//should never happen
					CUTK_ASSERT(false);
					return SKIP_SUBTREE;
				}				
			}

			_success = true;
			return SKIP_SUBTREE;
		}

		virtual NavigatorOption visit(Root &root, TreeMemory &memory) {
			if(!root.isVisitable()) {
				if(!makeRoot(root, memory)) {
					std::cerr << "[Error] not able to makeRoot in Refine. STOP is returned\n" << std::endl;
					//should never happen
					CUTK_ASSERT(false);
					return STOP;
				}
			}

			_success = true;
			return SKIP_SUBTREE;
		}

		bool canRefine(Leaf &leaf, TreeMemory &memory)
		{
			if(leaf.isEmpty()) return false;
			cutk::shared_ptr< Mutator<Traits> > mCanRefine = memory.mutatorFactory()->newCanRefine();
			leaf.accept(*mCanRefine, memory);
			return mCanRefine->success();
		}

		bool branchLeaf(Leaf &leaf, TreeMemory &memory)
		{
			if(!canRefine(leaf, memory)) {
				return false;
			}
			
			NodeHandle handle = leaf.getHandle();


			CUTK_ASSERT(  memory.getNode( leaf.getParent() ) );

			cutk::shared_ptr<Branch> newBranch = newBranchFrom(leaf, memory);
			CUTK_ASSERT(newBranch);

			if(!newBranch) return false;

			CUTK_ASSERT( newBranch->getLevel() == leaf.getLevel() );
			leaf.clear();
			memory.setNode(handle, newBranch);
			return true;
		}

		virtual cutk::shared_ptr<Branch> newBranchFrom(Leaf &leaf, TreeMemory &memory) const
		{
			cutk::shared_ptr<Branch> branch = memory.newBranchFrom(leaf);
			bool ok = this->makeBranch(*branch, memory);
			CUTK_ASSERT(ok);
			//subclass must set the globalHandle in makeBranch
			CUTK_ASSERT( !branch->getGlobalHandle().isNull() );

			if(!ok) return NULL;

			ok = insertAll(leaf.dataBegin(), leaf.dataEnd(), *branch, memory);
			
			CUTK_ASSERT(ok);
			return branch;
		}

		/**
		 * @brief use memory.newLeafFor(branch) to allocate the new leaf and call @a makeLeaf yourself on the newly created leaf.
		 * this method requires you to set the globalHandle which has to be uniquely identifiable in all procs. If the node has aliases
		 * all aliases have to have the same global id in the handle
		 */
		virtual bool makeBranch(Branch &branch, TreeMemory &memory) const = 0;

		/**
		 * @brief yourself on the newly created leaf in @a makeBranch
		 * this method requires you to set the globalHandle which has to be uniquely identifiable in all procs. If the node has aliases
		 * all aliases have to have the same global id in the handle
		 */
		virtual bool makeLeaf(Leaf &leaf, TreeMemory &memory) const = 0;

		virtual bool makeRoot(Root &root, TreeMemory &memory) const
		{
			return this->makeBranch(root, memory);
		}

		template<class IteratorT>
		bool insertAll(const IteratorT &begin, const IteratorT &end, Branch &branch, TreeMemory &memory) const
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


		virtual std::string getName() const
		{
			return "Insert";
		}

		private:
//			cutk::shared_ptr<Node> _node;
			bool _success;
	};
} /* geom */
#endif // CUTLIBPP_REFINE_H
