#ifndef CUTLIBPP_ROOT_H
#define CUTLIBPP_ROOT_H 

#include "cutlibpp_Base.hpp"
#include "cutlibpp_ForwardDeclarations.hpp"

namespace cutlibpp {
	template<class Traits> 
	class Root : public Branch<Traits> {
	private:
		typedef cutlibpp::Branch<Traits> super;

	public:
		using super::accept;

		virtual NavigatorOption accept(Visitor<Traits> &visitor, TreeMemory<Traits> &memory)
		{
			return visitor.visit(*this, memory);
		}

		virtual bool isRoot() const { return true; }


		Root()
		{
			this->setLevel(0);
			this->setHandle(0);
			this->setGlobalHandle(0);
		}

		virtual std::string getClass() const
		{
			return "Root";
		}

	
	};
}



#endif //CUTLIBPP_ROOT_H