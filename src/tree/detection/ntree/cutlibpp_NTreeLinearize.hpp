#ifndef CUTLIB_NTREE_LINEARIZE_H
#define CUTLIB_NTREE_LINEARIZE_H 

#include "cutlibpp_CanRefine.hpp"

namespace cutlibpp {
	template<class Tree>
	class NTreeLinearize : public Mutator<typename Tree::Traits> {
	public:
		typedef typename Tree::Traits Traits;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::TreeMemory<Traits> TreeMemory;

		
		virtual NavigatorOption visit(Node &node, TreeMemory &memory)
		{
			//TODO
			CUTK_UNUSED(node);
			CUTK_UNUSED(memory);
			CUTK_ASSERT(false);
			return CONTINUE;
		}	
	};
}


#endif //CUTLIB_NTREE_LINEARIZE_H