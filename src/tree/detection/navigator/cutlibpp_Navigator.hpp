
#ifndef CUTLIBPP_NAVIGATOR_H	
#define CUTLIBPP_NAVIGATOR_H	

#include "cutlibpp_NodeNavigator.hpp"
#include "cutlibpp_Visitor.hpp"

namespace cutlibpp {

	template <class Tree>
	class Navigator : public NodeNavigator<typename Tree::Traits> {
	public:
		typedef typename Tree::Traits Traits;
		typedef cutlibpp::Visitor<Traits> Visitor;

		using NodeNavigator<typename Tree::Traits>::walk;

		virtual ~Navigator() {}
		virtual bool walk(Tree &tree, Visitor &visitor) = 0;
	};
}

#endif //CUTLIBPP_NAVIGATOR_H	
