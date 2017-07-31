#ifndef CUTLIBPP_VISITOR_H
#define CUTLIBPP_VISITOR_H 

#include "cutlibpp_Base.hpp"
#include "cutlibpp_ForwardDeclarations.hpp"
#include "cutlibpp_NavigatorOption.hpp"

namespace cutlibpp {
	template<class Traits>
	class Visitor {
	public:
		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Branch<Traits> Branch;
		typedef cutlibpp::Root<Traits> Root;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::TreeMemory<Traits> TreeMemory;

		virtual NavigatorOption visit(Branch &branch, TreeMemory &memory)
		{
			return visit(static_cast<Node &>(branch), memory);
		}	

		virtual NavigatorOption visit(Root &root, TreeMemory &memory)
		{
			return visit(static_cast<Branch &>(root), memory);
		}

		virtual NavigatorOption visit(Leaf &leaf, TreeMemory &memory)
		{
			return visit(static_cast<Node &>(leaf), memory);
		}

		virtual NavigatorOption visit(Node &node, TreeMemory &memory)
		{
			//do nothing
			CUTK_UNUSED(node);
			CUTK_UNUSED(memory);
			return CONTINUE;
		}	

		virtual NodeHandle selection() const
		{
			return NodeHandle();
		}

		virtual ~Visitor() {}
	};
	
}



#endif //CUTLIBPP_VISITOR_H