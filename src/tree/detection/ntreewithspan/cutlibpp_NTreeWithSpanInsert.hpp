#ifndef CUTLIBPP_NTREE_WITH_SPAN_INSERT_H
#define CUTLIBPP_NTREE_WITH_SPAN_INSERT_H 


#include "cutlibpp_Insert.hpp"

namespace cutlibpp {
	template<class Tree>
	class NTreeWithSpanInsert : public Insert<Tree> {
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Traits::DataType DataType;

		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Branch<Traits> Branch;
		typedef cutlibpp::Root<Traits> Root;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::Visitor<Traits> Visitor;

		typedef cutlibpp::TreeMemory<Traits> TreeMemory;

		virtual bool match(const Node &node) const CUTK_OVERRIDE
		{
			return this->object().getBound().staticBound().intersects(node.getBound().staticBound());
		}

		virtual bool mustInsert(Leaf &node, TreeMemory &memory) CUTK_OVERRIDE{
			CUTK_UNUSED(node);
			CUTK_UNUSED(memory);
			return true;
		}

		virtual void mutate(Node &node, TreeMemory &memory) const CUTK_OVERRIDE {
			CUTK_UNUSED(memory);
			CUTK_ASSERT(!this->object().getBound().dynamicBound().isEmpty());
			// std::cout << node.getClass() << std::endl;
			node.getBound().dynamicBound() += this->object().getBound().dynamicBound();
		}

		explicit NTreeWithSpanInsert(const DataHandle &handle, const DataType &obj)
		: Insert<Tree>(handle, obj)
		{}
	};
}




#endif //CUTLIBPP_NTREE_WITH_SPAN_INSERT_H


