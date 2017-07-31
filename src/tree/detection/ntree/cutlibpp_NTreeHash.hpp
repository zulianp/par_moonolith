#ifndef CUTLIBPP_NTREE_HASH_H
#define CUTLIBPP_NTREE_HASH_H 


#include "cutlibpp_Base.hpp"
#include "cutlibpp_ForwardDeclarations.hpp"
#include "cutlibpp_Hash.hpp"

namespace cutlibpp {
	template<class Tree>
	class NTreeHash : public Hash<typename Tree::Traits> {
	public:
		typedef typename Tree::Traits Traits;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::TreeMemory<Traits> TreeMemory;
		typedef cutlibpp::Node<Traits> Node;

		enum {
			Dimension = Traits::Dimension
		};

		virtual ~NTreeHash() {}
		
		virtual std::string getName() const
		{
			return "Hash";
		}

		inline SizeType flattenedHash(const Node &node, const TreeMemory &memory) const
		{
			const SizeType depth = memory.stats().getNLevels();
			const SizeType shift = (depth - node.getLevel()) * Dimension;
			SizeType id = node.getGlobalHandle();
			return id << shift;
		}
	};	
}




#endif //CUTLIBPP_NTREE_HASH_H

