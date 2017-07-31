#ifndef CUTLIBPP_MATCH_H	
#define CUTLIBPP_MATCH_H	

#include "cutk_SharedPtr.hpp"

#include "cutlibpp_Mutator.hpp"
#include "cutlibpp_Node.hpp"
#include "cutlibpp_Leaf.hpp"
#include "cutlibpp_Branch.hpp"
#include "cutlibpp_Iterable.hpp"


namespace cutlibpp {


	template <class Tree>
	class Match : public Mutator<typename Tree::Traits> {
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Traits::DataType DataType;
		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Branch<Traits> Branch;
		typedef cutlibpp::Root<Traits> Root;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::Visitor<Traits> Visitor;

		typedef cutlibpp::TreeMemory<Traits> TreeMemory;

	private:
		typedef cutlibpp::IterableSet<DataHandle> IterableSet;
		typedef typename IterableSet::Container MatchSet;

	public:
		typedef typename MatchSet::const_iterator Iter;


		virtual bool match(Node &node) const = 0;
		virtual bool match(DataType &object) const = 0;

		// virtual bool mustContinue() const
		// {
		// 	return true;
		// }
		
		virtual bool canRefine(Leaf &leaf, TreeMemory &memory) const 
		{
			if(leaf.isEmpty()) return false;
			cutk::shared_ptr< Mutator<Traits> > mCanRefine = memory.mutatorFactory()->newCanRefine();
			leaf.accept(*mCanRefine, memory);
			return mCanRefine->success();
		}

		inline bool success() const { return !matches().empty(); }
		inline const Iter begin() { return matches().begin(); }
		inline const Iter end() { return matches().end(); }

		inline bool isEmpty() const { return matches().empty(); }
		inline SizeType nMatches() const { return matches().size(); }
		
		void insertMatch(const DataHandle &handle)
		{
			matches().insert(handle);
		}

		virtual NavigatorOption visit(Root &root, TreeMemory &memory) { 
			return visit(static_cast< Branch &>(root), memory); 
		}

		inline NavigatorOption visit(Leaf &leaf, TreeMemory &memory) { 
			if(leaf.isEmpty()) {
				return CONTINUE;
			}

			if(!match(leaf)) {
				return CONTINUE;
			}

			if (canRefine(leaf, memory)) {
				return REFINE;
			}

			collect(leaf.dataBegin(), leaf.dataEnd(), memory);
			return CONTINUE; 
		}

		inline NavigatorOption visit(Branch &branch, TreeMemory &memory) { 
			if(!match(branch)) {
				return SKIP_SUBTREE;
			}

			collect(branch.dataBegin(), branch.dataEnd(), memory);
			return CONTINUE; 
		}

		cutk::shared_ptr< Iterable<DataHandle> > result()
		{
			return _matches;
		}

		virtual ~Match() {}
		Match()
		:_matches(new IterableSet())
		{}

	private:
		inline MatchSet &matches()
		{
			return _matches->container();
		}
		
		inline  const MatchSet &matches() const
		{
			return _matches->container();
		}
		
		cutk::shared_ptr<IterableSet> _matches;


		template<class DataIter>
		inline void collect(DataIter begin, DataIter end, TreeMemory &memory)
		{
			for (DataIter it = begin; it != end; ++it) {
				if(match(memory.getData(*it))) { 
					matches().insert(*it);
				}
			}
		}
	};
}

#endif //CUTLIBPP_MATCH_H	
