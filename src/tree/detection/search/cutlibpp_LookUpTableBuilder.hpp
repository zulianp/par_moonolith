#ifndef CUTLIBPP_LOOK_UP_TABLE_BUILDER_H
#define CUTLIBPP_LOOK_UP_TABLE_BUILDER_H 

#include "cutk_SharedPtr.hpp"
#include "cutlibpp_Base.hpp"
#include "cutlibpp_Predicate.hpp"
#include "cutlibpp_LookUpTable.hpp"
#include "cutlibpp_TraversalAlgorithm.hpp"
#include "cutlibpp_Collector.hpp"

#include "cutk_VerboseObject.hpp"

namespace cutlibpp {


	template<class Tree>
	class LookUpTableBuilder : public cutk::VerboseObject {
	public:
		virtual ~LookUpTableBuilder() {}

		void setMustBuildDataLookUp(const bool value)
		{
			if(value) {
				_collector.reset();
			} else {
				_collector = cutk::make_shared< Collector<Tree> >();
			}
		}

		void addTraversalListener(const cutk::shared_ptr< TraversalListener<Tree> > &listener)
		{
			_listeners.push_back(listener);
		}


		/// @brief !!!Use this to instatntiate the traversal algorithm
		cutk::shared_ptr< TraversalAlgorithm<Tree> > newTraversalAlgorithm(Tree &tree, const SizeType rank, const cutk::shared_ptr<LookUpTable> &lookUpTable) 
		{
			cutk::shared_ptr< TraversalAlgorithm<Tree> > algorithm = cutk::make_shared< TraversalAlgorithm<Tree> >(tree, rank, lookUpTable);
			if(_collector) {
				_collector->setLookUpTable(lookUpTable);
				algorithm->addListener(_collector);
				algorithm->addListeners(_listeners.begin(), _listeners.end());
			}

			return algorithm;
		}

		virtual bool buildFor(express::Communicator &comm, Tree &tree, const cutk::shared_ptr<LookUpTable> &lookUpTable) = 0;
		LookUpTableBuilder()
		: _collector(cutk::make_shared< Collector<Tree> >())
		{}

	private:
		cutk::shared_ptr< Collector<Tree> > _collector;
		std::vector< cutk::shared_ptr< TraversalListener<Tree> > > _listeners;

	};
}

#endif //CUTLIBPP_LOOK_UP_TABLE_BUILDER_H

