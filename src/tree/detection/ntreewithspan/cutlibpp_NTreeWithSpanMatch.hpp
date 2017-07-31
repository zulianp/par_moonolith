#ifndef CUTLIBPP_NTREE_WITH_SPAN_MATCH_H
#define CUTLIBPP_NTREE_WITH_SPAN_MATCH_H 

#include "cutlibpp_Match.hpp"
#include "cutlibpp_Node.hpp"
#include "cutlibpp_Leaf.hpp"
#include "cutlibpp_Branch.hpp"


namespace cutlibpp {
	template<class Tree>
	class NTreeWithSpanMatch : public Match<Tree> {
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Traits::DataType DataType;
		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Branch<Traits> Branch;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::Root<Traits> Root;
		
		
		virtual bool match(Node &node) const
		{
			return _obj.getBound().intersects(node.getBound());
		}

		virtual bool match(DataType &object) const 
		{
			return _obj.getBound().intersects(object.getBound());
		}

		NTreeWithSpanMatch(const DataType &obj)
		: _obj(obj)
		{}

		virtual ~NTreeWithSpanMatch() {}

		inline const DataType &obj() const { return _obj; }
	private:
		DataType _obj;
	};
}




#endif //CUTLIBPP_NTREE_WITH_SPAN_MATCH_H


