#ifndef CUTLIBPP_MUTATOR_FACTORY_H
#define CUTLIBPP_MUTATOR_FACTORY_H 

#include "cutk_SharedPtr.hpp"
#include "cutlibpp_Base.hpp"
#include "cutlibpp_ForwardDeclarations.hpp"
#include "cutlibpp_RemoteNode.hpp"
#include "cutlibpp_BoundSynchronize.hpp"
#include "cutlibpp_LocalGather.hpp"
#include "cutlibpp_RefineAll.hpp"

namespace cutlibpp {
	template<class Traits>
	class MutatorFactory {
	public:
		typedef typename Traits::DataType DataType;
		typedef typename Traits::Bound Bound;
		typedef typename cutlibpp::Node<Traits> Node;


		virtual ~MutatorFactory() {}
		virtual cutk::shared_ptr< Mutator<Traits> > newCanRefine() const = 0;
		virtual cutk::shared_ptr< Mutator<Traits> > newRefine() const = 0;

		virtual cutk::shared_ptr< Mutator<Traits> > newInsert(const DataHandle &handle, const DataType &data) const = 0;
		virtual cutk::shared_ptr< Mutator<Traits> > newBoundExpand(const DataType &data) const = 0;
		virtual cutk::shared_ptr< Mutator<Traits> > newBoundExpand(const Bound &bound) const = 0;
		virtual cutk::shared_ptr< Mutator<Traits> > newMatch(const DataType &data) const = 0;
		virtual cutk::shared_ptr< Mutator<Traits> > newLocalGather() const
		{
			return cutk::make_shared< LocalGather<Traits> >();
		}

        virtual cutk::shared_ptr< Mutator<Traits> > newRefineAll() const
        {
            return cutk::make_shared< RefineAll<Traits> >();
        }


		virtual cutk::shared_ptr< Hash<Traits> > newHash() const = 0;

		///@brief override it to extend with new mutators (does not return default mutators)
		virtual cutk::shared_ptr< Mutator<Traits> > newMutator(const std::string &name)
		{
			CUTK_UNUSED(name);
			return NULL;
		}

		virtual cutk::shared_ptr< NodeNavigator<Traits> > newNodeNavigator() const
		{
			//Implement in subclass
			CUTK_ASSERT(false);
			return NULL;
		}

		//FIXME find the right place for this or change the name of this class
		virtual cutk::shared_ptr< RemoteNode<Node> > newRemoteNode() const
		{
			return cutk::make_shared< RemoteNode<Node> >();
		}

		virtual cutk::shared_ptr< BoundSynchronize<Traits> > newBoundSynchronize() const = 0; 
	};
}

#endif //CUTLIBPP_MUTATOR_FACTORY_H


