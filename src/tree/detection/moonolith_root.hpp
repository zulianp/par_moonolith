#ifndef MOONOLITH_ROOT_HPP
#define MOONOLITH_ROOT_HPP

#include "moonolith_forward_declarations.hpp"

namespace moonolith {

	template<class Traits> 
	class Root : public Branch<Traits> {
	private:
		typedef moonolith::Branch<Traits> super;

	public:
		using super::accept;

		virtual NavigatorOption accept(Visitor<Traits> &visitor, TreeMemory<Traits> &memory) override
		{
			return visitor.visit(*this, memory);
		}

		virtual bool is_root() const override { return true; }

		Root()
		{
			this->set_level(0);
			this->set_handle(0);
			this->set_global_handle(0);
		}

		virtual std::string getClass() const
		{
			return "Root";
		}
	};
}

#endif //MOONOLITH_ROOT_HPP
