#ifndef MOONOLITH_N_TREE_REFINE_HPP
#define MOONOLITH_N_TREE_REFINE_HPP

#include "moonolith_refine.hpp"
#include "moonolith_ntree_bound_partition.hpp"

namespace moonolith {

	template<class Tree>
	class NTreeRefine : public Refine<Tree> {
	public:
		enum { Dimension = Tree::Traits::Dimension };

		typedef typename Tree::Traits Traits;
		typedef typename Traits::DataType DataType;
		typedef moonolith::Node<Traits> Node;
		typedef moonolith::Branch<Traits> Branch;
		typedef moonolith::Leaf<Traits> Leaf;
		typedef moonolith::Root<Traits> Root;
		typedef moonolith::TreeMemory<Traits> TreeMemory;
		typedef std::make_unsigned<Integer>::type UnsignedInteger;

		static const Integer K = express::StaticPow<2, Dimension>::value;
		static const Integer ID_SHIFT = express::StaticUpperBound<K, 10>::value;

		inline static Integer get_id_shift()
		{
			return ID_SHIFT;
		}

		/**
		 * @brief use memory.new_leaf_for(branch) to allocate the new leaf and call @a make_leaf yourself on the newly created leaf.
		 */
		virtual bool make_branch(Branch &branch, TreeMemory &memory) const
		{
			typedef NTreeBoundPartition<typename Traits::Bound, Dimension> BoundPartitioner;
			typedef typename BoundPartitioner::IntVector IntVector;

			assert(!branch.bound().empty()); 
			if(branch.bound().empty()) {
				return false;
			}

			// const Integer n = express::Math<Integer>::Pow(2, Dimension);
			branch.set_number_of_children(K);
			for (Integer i = 0; i < K; i++) {
				std::shared_ptr<Leaf> leaf = memory.new_leaf_for(branch);

				leaf->set_bound(BoundPartitioner::new_sub_cell(branch.bound(), i));
				branch.set_child_at(i, *leaf);
				std::shared_ptr<Branch> parent = std::static_pointer_cast<Branch>( memory.node( leaf->parent() ) );
				leaf->set_global_handle(encode(parent->global_handle(), i));
			}

			return true;
		}

		inline Integer encode(const Integer parentCode, const Integer childNumber) const
		{
			return MortonEncoder<Integer, Dimension>::encode_child(parentCode, childNumber);
		}

		/**
		 * @brief yourself on the newly created leaf in @a make_branch
		 * this method requires you to set the globalHandle which has to be uniquely identifiable in all procs. If the node has aliases
		 * all aliases have to have the same global id in the handle
		 */
		virtual bool make_leaf(Leaf &, TreeMemory &) const
		{
		 	// std::shared_ptr<Branch> parent = std::static_pointer_cast<Branch>( memory.node( leaf.parent() ) );
		 	// leaf.set_global_handle( parent->global_handle().id() * 
		 	// 	get_id_shift() + 
		 	// 	(leaf.getPositionInParent() + 1)  
		 	// 	);
			assert(false && "Cannot call this method, ... sorry!");
			return true;
		}

	};
}


#endif //MOONOLITH_N_TREE_REFINE_HPP
