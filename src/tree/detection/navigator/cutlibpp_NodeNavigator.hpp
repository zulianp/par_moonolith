#ifndef CUTLIBPP_NODE_NAVIGATOR_H
#define CUTLIBPP_NODE_NAVIGATOR_H 

#include "cutlibpp_NavigatorOption.hpp"
#include "cutlibpp_Visitor.hpp"
#include "cutlibpp_Node.hpp"
#include "cutlibpp_Leaf.hpp"
#include "cutlibpp_Branch.hpp"
#include "cutlibpp_Root.hpp"

namespace cutlibpp {
	template<class _Traits>
	class NodeNavigator : public Visitor<_Traits>  {
	public:
		typedef _Traits Traits;
		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Branch<Traits> Branch;
		typedef cutlibpp::Root<Traits> Root;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::Visitor<Traits> Visitor;
		typedef cutlibpp::TreeMemory<Traits> TreeMemory;

		virtual ~NodeNavigator() {}
		virtual NavigatorOption walk(Root &root, Visitor &visitor, TreeMemory &memory) 
		{
			return walk(static_cast< Branch & >(root), visitor, memory);
		}

		virtual NavigatorOption walk(Branch &branch, Visitor &visitor, TreeMemory &memory) = 0;
		virtual NavigatorOption walk(Leaf &leaf, Visitor &visitor, TreeMemory &memory) = 0;
	};
}

#endif //CUTLIBPP_NODE_NAVIGATOR_H
