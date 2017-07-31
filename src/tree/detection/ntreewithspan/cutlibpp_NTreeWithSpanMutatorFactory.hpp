#ifndef CUTLIBPP_NTREE_WITH_SPAN_MUTATOR_FACTORY_H
#define CUTLIBPP_NTREE_WITH_SPAN_MUTATOR_FACTORY_H 

#include "cutk_SharedPtr.hpp"

#include "cutlibpp_MutatorFactory.hpp"
#include "cutlibpp_NTreeCanRefine.hpp"
#include "cutlibpp_NTreeRefine.hpp"
#include "cutlibpp_NTreeBoundExpand.hpp"
#include "cutlibpp_NTreeWithSpanBoundExpand.hpp"
#include "cutlibpp_NTreeWithSpanInsert.hpp"
#include "cutlibpp_NTreeWithSpanMatch.hpp"

#include "cutlibpp_NTreeBoundSynchronize.hpp"
#include "cutlibpp_NTreeHash.hpp"


namespace cutlibpp {
	template<class Tree>
	class NTreeWithSpanMutatorFactory : public MutatorFactory<typename Tree::Traits> {
	public:
		
		typedef typename Tree::Traits Traits;
		typedef typename Traits::DataType DataType;
		typedef typename Traits::Bound Bound;
		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Branch<Traits> Branch;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::Root<Traits> Root;
		typedef cutlibpp::TreeMemory<Traits> TreeMemory;

		void setRefineParams(const SizeType maxLeafSize, const SizeType maxDepth)
		{
			_maxLeafSize = maxLeafSize;
			_maxDepth = maxDepth;
		}

		virtual cutk::shared_ptr< Mutator<Traits> > newCanRefine() const 
		{
			return  cutk::make_shared< NTreeCanRefine<Tree> >(_maxLeafSize, _maxDepth);
		}

		virtual cutk::shared_ptr< Mutator<Traits> >  newInsert(const DataHandle &handle, const DataType &data) const
		{
			return cutk::make_shared<  NTreeWithSpanInsert<Tree> >(handle, data);
		}

		virtual cutk::shared_ptr< Mutator<Traits> > newRefine() const 
		{
			return cutk::make_shared< NTreeRefine<Tree> >();

		}

		virtual cutk::shared_ptr< Mutator<Traits> > newBoundExpand(const DataType &data) const 
		{
			return cutk::make_shared< NTreeBoundExpand<Tree> >(data);
		}

		virtual cutk::shared_ptr< Mutator<Traits> > newBoundExpand(const Bound &bound) const 
		{
			return cutk::make_shared< NTreeBoundExpand<Tree> >(bound);
		}

		virtual cutk::shared_ptr< Mutator<Traits> > newMatch(const DataType &data) const
		{
			return cutk::make_shared< NTreeWithSpanMatch<Tree> >(data);
		}

		virtual cutk::shared_ptr< NodeNavigator<Traits> > newNodeNavigator() const
		{
			return cutk::make_shared< BreadthFirstNavigator<Tree> >();
		}

		virtual cutk::shared_ptr< RemoteNode<Node> > newRemoteNode() const
		{
			return cutk::make_shared< RemoteNodeWithBounds<Node> >();
		}

		virtual cutk::shared_ptr< BoundSynchronize<Traits> > newBoundSynchronize() const
		{
			return cutk::make_shared< NTreeBoundSynchronize<Tree> >();
		}

		virtual cutk::shared_ptr< Hash<Traits> > newHash() const 
		{
			return cutk::make_shared< NTreeHash<Tree> >();
		}


		NTreeWithSpanMutatorFactory()
		: _maxLeafSize(DEFAULT_REFINE_MAX_ELEMENTS), _maxDepth(DEFAULT_REFINE_DEPTH)
		{}


	private:
		SizeType _maxLeafSize, _maxDepth;
	};
}

#endif //CUTLIBPP_MUTATOR_FACTORY_H


