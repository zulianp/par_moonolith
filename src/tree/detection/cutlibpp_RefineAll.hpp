#ifndef CUTLIBPP_REFINE_ENTIRE_TREE_MUTATOR_H
#define CUTLIBPP_REFINE_ENTIRE_TREE_MUTATOR_H 


#include "cutlibpp_Mutator.hpp"
#include "cutlibpp_ForwardDeclarations.hpp"

namespace cutlibpp {
	template<class Traits>
	class RefineAll : public Mutator<Traits> {
	public:
		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::TreeMemory<Traits> TreeMemory;

		virtual NavigatorOption visit(Node &node, TreeMemory &memory) {
			CUTK_UNUSED(node);
			CUTK_UNUSED(memory);
			return CONTINUE;
		}

		virtual NavigatorOption visit(Leaf &node, TreeMemory &memory) {
			CUTK_UNUSED(node);
			CUTK_UNUSED(memory);

            if(canRefine(node, memory)) {
                return REFINE;
            } else {
                return CONTINUE;
            }
		}

		virtual bool canRefine(Leaf &leaf, TreeMemory &memory) const
		{
			if(leaf.isEmpty()) return false;
			cutk::shared_ptr< Mutator<Traits> > mCanRefine = memory.mutatorFactory()->newCanRefine();
			leaf.accept(*mCanRefine, memory);
			return mCanRefine->success();
		}

		virtual bool success() const 
		{
			return true;
		}
	};
}


#endif //CUTLIBPP_REFINE_ENTIRE_TREE_MUTATOR_H

