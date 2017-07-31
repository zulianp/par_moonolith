#ifndef CUTLIBPP_NTREE_WITH_TAGS_MUTATOR_FACTORY_H
#define CUTLIBPP_NTREE_WITH_TAGS_MUTATOR_FACTORY_H 

#include "cutk_SharedPtr.hpp"

#include "cutlibpp_MutatorFactory.hpp"
#include "cutlibpp_NTreeCanRefine.hpp"
#include "cutlibpp_NTreeRefine.hpp"
#include "cutlibpp_NTreeBoundExpand.hpp"
#include "cutlibpp_NTreeWithTagsBoundExpand.hpp"
#include "cutlibpp_NTreeWithTagsInsert.hpp"
#include "cutlibpp_NTreeWithTagsMatch.hpp"

#include "cutlibpp_NTreeWithTagsBoundSynchronize.hpp"
#include "cutlibpp_NTreeHash.hpp"
#include "cutlibpp_NTreeWithTagsRefineAll.hpp"

namespace cutlibpp {
	template<class Tree>
	class NTreeWithTagsMutatorFactory : public MutatorFactory<typename Tree::Traits> {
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
			return cutk::make_shared<  NTreeWithTagsInsert<Tree> >(handle, data);
		}

		virtual cutk::shared_ptr< Mutator<Traits> > newRefine() const 
		{
			return cutk::make_shared< NTreeRefine<Tree> >();

		}

		virtual cutk::shared_ptr< Mutator<Traits> > newBoundExpand(const DataType &data) const 
		{
			return cutk::make_shared< NTreeWithTagsBoundExpand<Tree> >(data);
		}

		virtual cutk::shared_ptr< Mutator<Traits> > newBoundExpand(const Bound &bound) const 
		{
			return cutk::make_shared< NTreeWithTagsBoundExpand<Tree> >(bound);
		}

		virtual cutk::shared_ptr< Mutator<Traits> > newMatch(const DataType &data) const
		{
			return cutk::make_shared< NTreeWithTagsMatch<Tree> >(data, _predicate);
		}

		virtual cutk::shared_ptr< NodeNavigator<Traits> > newNodeNavigator() const
		{
			return cutk::make_shared< BreadthFirstNavigator<Tree> >();
		}

		virtual cutk::shared_ptr< RemoteNode<Node> > newRemoteNode() const
		{
			return cutk::make_shared< RemoteNodeWithTags<Node> >(_predicate);
		}

		virtual cutk::shared_ptr< BoundSynchronize<Traits> > newBoundSynchronize() const
		{
			return cutk::make_shared< NTreeWithTagsBoundSynchronize<Tree> >(_predicate);
		}

		virtual cutk::shared_ptr< Hash<Traits> > newHash() const 
		{
			return cutk::make_shared< NTreeHash<Tree> >();
		}

		virtual cutk::shared_ptr< Mutator<Traits> > newRefineAll() const
		{
			return cutk::make_shared< NTreeWithTagsRefineAll<Tree> >(_predicate);
		}




		NTreeWithTagsMutatorFactory(const cutk::shared_ptr<Predicate> &predicate)
		: _maxLeafSize(DEFAULT_REFINE_MAX_ELEMENTS), _maxDepth(DEFAULT_REFINE_DEPTH), _predicate(predicate)
		{}


	private:
		SizeType _maxLeafSize, _maxDepth;
		cutk::shared_ptr<Predicate> _predicate;
	};
}

#endif //CUTLIBPP_MUTATOR_FACTORY_H


