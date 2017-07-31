#ifndef CUTLIBPP_NTREE_WITH_TAG_INSERT_H
#define CUTLIBPP_NTREE_WITH_TAG_INSERT_H 


#include "cutlibpp_NTreeWithSpanInsert.hpp"

#include <algorithm> 

namespace cutlibpp {
	template<class Tree>
	class NTreeWithTagsInsert : public NTreeWithSpanInsert<Tree> {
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

		inline bool hasTag(const Node &node, const SizeType tag) const 
		{
			return std::find (node.tags().begin(), node.tags().end(), tag) != node.tags().end();
		}

		virtual bool mustInsert(Leaf &node, TreeMemory &memory) CUTK_OVERRIDE {
			CUTK_UNUSED(node);
			CUTK_UNUSED(memory);
			return true;
		}

		virtual void mutate(Node &node, TreeMemory &memory) const CUTK_OVERRIDE {
			NTreeWithSpanInsert<Tree>::mutate(node, memory);

			
			if(!hasTag(node, this->object().tag())) {
				node.tags().push_back(this->object().tag());
			}
		}

		explicit NTreeWithTagsInsert(const DataHandle &handle, const DataType &obj)
		: NTreeWithSpanInsert<Tree>(handle, obj)
		{}
	};
}



#endif //CUTLIBPP_NTREE_WITH_TAG_INSERT_H


