#ifndef CUTLIBPP_NTREE_INSERT_H
#define CUTLIBPP_NTREE_INSERT_H 


#include "cutlibpp_Insert.hpp"

namespace cutlibpp {
	template<class Tree>
	class NTreeInsert : public Insert<Tree> {
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Traits::DataType DataType;

		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Branch<Traits> Branch;
		typedef cutlibpp::Root<Traits> Root;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::Visitor<Traits> Visitor;

		typedef cutlibpp::TreeMemory<Traits> TreeMemory;

		virtual bool match(const Node &node) const 
		{
			// return this->object().getBound().intersects(node.getBound());
			return node.getBound().intersects(this->object().getBound());
		}

		virtual bool mustInsert(Leaf &node, TreeMemory &memory) {
			CUTK_UNUSED(node);
			CUTK_UNUSED(memory);
			return true;
		}



		explicit NTreeInsert(const DataHandle &handle, const DataType &obj)
		: Insert<Tree>(handle, obj)
		{}
	};
}




#endif //CUTLIBPP_NTREE_INSERT_H


