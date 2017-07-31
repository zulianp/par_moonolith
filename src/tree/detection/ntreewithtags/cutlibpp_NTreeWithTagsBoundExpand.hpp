#ifndef CUTLIB_NTREE_WITH_TAGS_BOUND_EXPAND_H
#define CUTLIB_NTREE_WITH_TAGS_BOUND_EXPAND_H


#include "cutlibpp_NTreeBoundExpand.hpp"

namespace cutlibpp {
	template<class Tree>
	class NTreeWithTagsBoundExpand : public NTreeBoundExpand<Tree> {
	public:
		typedef typename Tree::Traits Traits;

		typedef typename Traits::Bound Bound;
		typedef typename Traits::DataType DataType;

		typedef cutlibpp::Node<Traits> Node;

		void mutate(Node &node) const CUTK_OVERRIDE
		{
			if(_tag != -1 && !node.hasTag(_tag)) {
				node.tags().push_back(_tag);
			}
		}
		
	
		NTreeWithTagsBoundExpand(const DataType &obj)
		: NTreeBoundExpand<Tree> (obj.getBound()), _tag(obj.tag())
		{}

		NTreeWithTagsBoundExpand(const Bound &bound)
		: NTreeBoundExpand<Tree>(bound), _tag(-1)
		{}
		
	private:
		SizeType _tag;
	};
}


#endif //CUTLIB_NTREE_WITH_TAGS_BOUND_EXPAND_H