#ifndef CUTLIB_NTREE_BOUND_EXPAND_H
#define CUTLIB_NTREE_BOUND_EXPAND_H


#include "cutlibpp_BoundExpand.hpp"

namespace cutlibpp {
	template<class Tree>
	class NTreeBoundExpand : public BoundExpand<Tree> {
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Traits::Bound Bound;
		typedef typename Traits::DataType DataType;
		
		virtual bool expand(Bound &bound)
		{
			bound += _bound;
			return true;
		}
		
		NTreeBoundExpand(const DataType &obj)
		: _bound(obj.getBound())
		{}

		NTreeBoundExpand(const Bound &bound)
		: _bound(bound)
		{}
		
	private:
		Bound _bound;
	};
}


#endif //CUTLIB_NTREE_BOUND_EXPAND_H