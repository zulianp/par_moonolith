#ifndef CUTLIBPP_CHECK_CAN_REFINE_H	
#define CUTLIBPP_CHECK_CAN_REFINE_H	

#include "cutlibpp_CanRefine.hpp"

namespace cutlibpp {


	template <class Tree>
	class CheckCanRefine : public Mutator<typename Tree::Traits> {
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Traits::DataType DataType;
		typedef typename Traits::Bound Bound;

		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Branch<Traits> Branch;
		typedef cutlibpp::Root<Traits> Root;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::TreeMemory<Traits> TreeMemory;
		
		CheckCanRefine()
		: _success(false)
		{}

		virtual NavigatorOption visit(Root &root, TreeMemory &memory) { 
			CUTK_UNUSED(root);
			_canRefine = memory.mutatorFactory()->newCanRefine();
			return CONTINUE;
		}

		inline NavigatorOption visit(Leaf &leaf, TreeMemory &memory) {
			_canRefine->clear();
			 leaf.accept(*_canRefine, memory);
			_success |= _canRefine->success();

			if(_success) {
				std::cout << "iiiiiiiiiiiiiiiiiiiiiiiiii" <<std::endl;
				leaf.describe(std::cout);
				std::cout << "iiiiiiiiiiiiiiiiiiiiiiiiii" <<std::endl;
			}
			
			if(_success) return STOP;

			return CONTINUE;
		}

		inline NavigatorOption visit(Branch &branch, TreeMemory &memory) { 
			CUTK_UNUSED(branch);
			CUTK_UNUSED(memory);
			return CONTINUE;
		}

		virtual ~CheckCanRefine() {}

		inline bool success() const 
		{
			return _success;
		}

	private:
		bool _success;
		cutk::shared_ptr< Mutator<Traits> > _canRefine;
	};
}

#endif //CUTLIBPP_CHECK_CAN_REFINE_H	
