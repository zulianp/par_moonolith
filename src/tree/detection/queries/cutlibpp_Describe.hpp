#ifndef CUTLIBPP_DESCRIBE_H
#define CUTLIBPP_DESCRIBE_H 

#include "cutlibpp_ForwardDeclarations.hpp"
#include "cutlibpp_NavigatorOption.hpp"

namespace cutlibpp {
	template<class Tree>
	class Describe : public Visitor<typename Tree::Traits> {
	public:


		Describe(std::ostream &os)
		: _os(os)
		{}

		typedef typename Tree::Traits Traits;
		NavigatorOption visit(Node<Traits> &node, TreeMemory<Traits> &memory)
		{
			CUTK_UNUSED(memory);
			_os << "---------------------------------------------------\n";
			node.describe(_os);
			return CONTINUE;
		}

		NavigatorOption visit(Root<Traits> &root, TreeMemory<Traits> &memory)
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
		NavigatorOption visit(Node<Traits> &node, TreeMemory<Traits> &memory)
		{
			CUTK_UNUSED(memory);
			_os << "---------------------------------------------------\n";
			node.describe(_os);
			_os << node.getBound() << "\n";
			return CONTINUE;
		}

		NavigatorOption visit(Root<Traits> &root, TreeMemory<Traits> &memory)
		{
			memory.describe(_os);
			_os << "---------------------------------------------------\n";
			root.describe(_os);
			_os << root.getBound() << "\n";
			return CONTINUE;
		}

	private:
		std::ostream &_os;
	};
}



#endif //CUTLIBPP_DESCRIBE_H
