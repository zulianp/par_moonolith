#ifndef CUTLIB_NTREE_CAN_REFINE_H
#define CUTLIB_NTREE_CAN_REFINE_H 


#include "cutlibpp_CanRefine.hpp"

namespace cutlibpp {
	template<class Tree>
	class NTreeCanRefine : public CanRefine<Tree> {
	public:
		typedef typename Tree::Traits Traits;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::TreeMemory<Traits> TreeMemory;
		
		NTreeCanRefine(const SizeType maxLeafSize, const SizeType maxDepth)
		: _maxLeafSize(maxLeafSize), _maxDepth(maxDepth)
		{}

		inline bool canRefine(const Leaf &leaf, const TreeMemory &memory) const
		{
			CUTK_UNUSED(memory);
			CUTK_ASSERT(leaf.getLevel() <= _maxDepth);
			return (leaf.size() > _maxLeafSize) && (leaf.getLevel() < _maxDepth);
		}
		

	private:
		SizeType _maxLeafSize, _maxDepth;
	};
}


#endif //CUTLIB_NTREE_CAN_REFINE_H