#ifndef MOONOLITH_NTREE_CAN_REFINE_HPP
#define MOONOLITH_NTREE_CAN_REFINE_HPP

#include "moonolith_can_refine.hpp"

namespace moonolith {

	template<class Tree>
	class NTreeCanRefine : public CanRefine<Tree> {
	public:
		typedef typename Tree::Traits Traits;
		typedef moonolith::Leaf<Traits> Leaf;
		typedef moonolith::TreeMemory<Traits> TreeMemory;
		
		NTreeCanRefine(const Integer max_leaf_size, const Integer max_depth)
		: max_leaf_size_(max_leaf_size), max_depth_(max_depth)
		{}

		inline bool can_refine(const Leaf &leaf, const TreeMemory &memory) const
		{
			CUTK_UNUSED(memory);
			CUTK_ASSERT(leaf.level() <= max_depth_);
			return (leaf.size() > max_leaf_size_) && (leaf.level() < max_depth_);
		}
		
	private:
		Integer max_leaf_size_, max_depth_;
	};
}

#endif //MOONOLITH_NTREE_CAN_REFINE_HPP
