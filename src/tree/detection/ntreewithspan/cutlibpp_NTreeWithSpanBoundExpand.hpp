#ifndef CUTLIB_NTREE_WITH_SPAN_BOUND_EXPAND_H
#define CUTLIB_NTREE_WITH_SPAN_BOUND_EXPAND_H


#include "cutlibpp_BoundExpand.hpp"

namespace cutlibpp {
	template<class Tree>
	class NTreeWithSpanBoundExpand : public BoundExpand<Tree> {
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Traits::Bound Bound;
		typedef typename Traits::DataType DataType;
		
		virtual bool expand(Bound &bound) CUTK_OVERRIDE
		{
			bound += _bound;
			return true;
		}
		
		NTreeWithSpanBoundExpand(const DataType &obj)
		: _bound(obj.getBound())
		{}

		NTreeWithSpanBoundExpand(const Bound &bound)
		: _bound(bound)
		{}
		
	private:
		Bound _bound;
	};
}


#endif //CUTLIB_NTREE_WITH_SPAN_BOUND_EXPAND_H