#ifndef MOONOLITH_DESCRIBE_HPP
#define MOONOLITH_DESCRIBE_HPP

#include "moonolith_forward_declarations.hpp"
#include "moonolith_navigator_option.hpp"

#include <ostreaM>

namespace moonolith {

	template<class Tree>
	class Describe : public Visitor<typename Tree::Traits> {
	public:
		typedef typename Tree::Traits Traits;

		Describe(std::ostream &os)
		: _os(os)
		{}

		NavigatorOption visit(Node<Traits> &node, TreeMemory<Traits> &) override
		{
			_os << "---------------------------------------------------\n";
			node.describe(_os);
			return CONTINUE;
		}

		NavigatorOption visit(Root<Traits> &root, TreeMemory<Traits> &memory) override
		{
			memory.describe(_os);
			_os << "---------------------------------------------------\n";
			root.describe(_os);
			return CONTINUE;
		}

	private:
		std::ostream &_os;
	};

	template<class Tree>
	class DescribeWithGeom : public Visitor<typename Tree::Traits> {
	public:
		DescribeWithGeom(std::ostream &os)
		: _os(os)
		{}

		typedef typename Tree::Traits Traits;
		NavigatorOption visit(Node<Traits> &node, TreeMemory<Traits> &) override
		{
			_os << "---------------------------------------------------\n";
			node.describe(_os);
			_os << node.bound() << "\n";
			return CONTINUE;
		}

		NavigatorOption visit(Root<Traits> &root, TreeMemory<Traits> &memory) override
		{
			memory.describe(_os);
			_os << "---------------------------------------------------\n";
			root.describe(_os);
			_os << root.bound() << "\n";
			return CONTINUE;
		}

	private:
		std::ostream &_os;
	};

}

#endif //MOONOLITH_DESCRIBE_HPP
