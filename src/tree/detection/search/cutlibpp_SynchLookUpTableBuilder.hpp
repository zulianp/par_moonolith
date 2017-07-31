#ifdef WITH_MPI

#ifndef CUTLIBPP_SYNCH_LOOK_UP_TABLE_BUILDER_H
#define CUTLIBPP_SYNCH_LOOK_UP_TABLE_BUILDER_H

#include "cutk_SharedPtr.hpp"

#include "cutlibpp_Base.hpp"


#include "express_Communicator.hpp"
#include "ParallelExpress.hpp"

#include "cutlibpp_LookUpTableBuilder.hpp"
#include "cutlibpp_BoundSynchronize.hpp"
#include "cutlibpp_LookUpTable.hpp"
#include "cutlibpp_Predicate.hpp"
#include "cutlibpp_BoundSynchronize.hpp"
#include "cutlibpp_TraversalAlgorithm.hpp"
#include "cutlibpp_BroadPhaseDetector.hpp"

namespace cutlibpp {
	template<class Tree>
	class SynchLookUpTableBuilder : public LookUpTableBuilder<Tree> {
	public:
		void setBoundSynchronize(const cutk::shared_ptr< BoundSynchronize<typename Tree::Traits> > &boundSynchronize)
		{
			_boundSynchronize = boundSynchronize;
		}
		
		cutk::shared_ptr< BoundSynchronize<typename Tree::Traits> > getBoundSynchronize()
		{
			return _boundSynchronize;
		}
		
		bool buildFor(express::Communicator &comm, Tree &tree, const cutk::shared_ptr<LookUpTable> &lookUpTable)
		{
			using express::Express;
			using express::Array;

            assert(!comm.hasPendingRequests());

			clear();


            if(this->verbose()) {
                if(comm.isRoot()) std::cout << "Using SynchLookUpTableBuilder" << std::endl;
            }

			if(!_boundSynchronize) {
				_boundSynchronize = tree.mutatorFactory()->newBoundSynchronize();
			}

			BroadPhaseDetector<Tree> bpDetector;
			bpDetector.setVerbose(this->verbose());
			if(!bpDetector.detect(comm, tree, *_boundSynchronize)) {
                assert(false);
				return false;
			}

            assert(!comm.hasPendingRequests());


			CUTK_DEBUG( Array<SizeType> connected(comm.size()); connected.allSet(0); );

			for(SizeType rank = 0; rank < comm.size(); ++rank) {
					//Skip self
				if(rank == comm.rank()) continue;

				if(_boundSynchronize->intersecting(rank)) {
					_stats.nRelatedProcs++;
					_traversals.push_back(this->newTraversalAlgorithm(tree, rank, lookUpTable));

					CUTK_DEBUG( connected[rank] = 1);
				}
			}

			if(this->verbose()) express::RootDescribe("[Status] Broad-phase detection END", comm, Express::Instance().logger().os());

            CUTK_DEBUG({ if(this->verbose()) { SynchDescribe(connected, comm, std::cout); }});
			////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
			
			//BEGIN: Middle-phase detection
			_recvBuffers.resize(comm.size());
			_sendBuffers.resize(comm.size());
			

			express::Array<SizeType, express::Resizable> indexMap(comm.size());
			CUTK_DEBUG( indexMap.allSet(-1) );
			
			
			CUTK_DEBUG(
				express::Array<bool> rcvCheck(comm.size());
				express::Array<bool> sendCheck(comm.size());
				);
			
			
			SizeType previousNTraversals = -1;
			while(!_traversals.empty()) {
				_stats.nLevels++;
				const SizeType levelTag = _stats.nLevels;
				
				CUTK_DEBUG( rcvCheck.allSet(false) );
				CUTK_DEBUG( sendCheck.allSet(false) );


				
				comm.clear();
				
				if(this->verbose()) Express::Instance().logger().os() << comm << "level " << _stats.nLevels << " nTraverals " << _traversals.size() << std::endl;
				
				//Send all level info
				for(TraversalIter it = _traversals.begin(); it != _traversals.end(); ++it) {
					const SizeType rank = (*it)->getRank();
					OutputBuffer &os = _sendBuffers[rank];

					CUTK_ASSERT_EQUAL_MSG(rank, (*it)->getRank(), "On rank: " + cutk::ToString(comm.rank()));

					os.clear();
					(*it)->writeNextLevel(os);
					comm.iSend(os, rank, levelTag);
					
					if(this->verbose())	Express::Instance().logger().os() << comm << " Sending " << os.size() << " bytes to " << rank << std::endl;
					CUTK_ASSERT(!sendCheck[rank]);
					CUTK_DEBUG( sendCheck[rank] = true );
				}
				
				///remap index
				const SizeType nTraversals = _traversals.size();
				if(previousNTraversals != nTraversals) {
					SizeType index = 0;
					for(TraversalIter it = _traversals.begin(); it != _traversals.end(); ++it, ++index)
					{

						// Express::Instance().logger().os() << (*it)->getRank() << " -> " << index << std::endl;
						indexMap[(*it)->getRank()] = index;
					}
					
					previousNTraversals = nTraversals;
				}

				for(SizeType i = 0; i < nTraversals; ++i) {
					SizeType rank, size;
					while (! comm.iProbeAnyWithTag<cutk::byte>(&rank, &size, levelTag) ) {}


						CUTK_ASSERT(size > 0);
					InputBuffer &is(_recvBuffers[rank]);
					
					CUTK_DEBUG(
						if(rcvCheck[rank]) {
							Express::Instance().logger().os() << comm << " Already received " << is.size() << " bytes from " << rank << std::endl;
						}
						);
					
					if(this->verbose())	Express::Instance().logger().os() << comm << " Receiving " << size << " bytes from " << rank << " at level " << levelTag << std::endl;
					CUTK_ASSERT_MSG(!rcvCheck[rank], "On rank " + cutk::ToString(comm.rank()));
					CUTK_DEBUG( rcvCheck[rank] = true );
					
					
					
					is.clear();
					is.reserve(size);
					comm.iRecv(is.rawPtr(), size, rank, levelTag);
				}
				
				for(SizeType i = 0; i < nTraversals; ++i) {
					SizeType rank, index;
					while (!comm.testRecvAny( &rank, &index )) {}

						InputBuffer &is(_recvBuffers[rank]);
					const SizeType mappedIndex = indexMap[rank];
					
					
					if(this->verbose()) Express::Instance().logger().os() << "Processing Traversal for " << rank << std::endl;	
					if(this->verbose()) Express::Instance().logger().os() << comm << " reading next level, index=" << mappedIndex <<  ", rank=" << rank << std::endl;
					if(this->verbose()) Express::Instance().logger().os() << cutk::ToString(indexMap.begin(), indexMap.end()) << std::endl;
					
					CUTK_ASSERT(mappedIndex >= 0);
					CUTK_ASSERT_EQUAL_MSG(rank, _traversals[mappedIndex]->getRank(), "On rank: " + cutk::ToString(comm.rank()));
					CUTK_ASSERT(mappedIndex < SizeType(_traversals.size()));
					

					_traversals[mappedIndex]->readNextLevel(is);
					_traversals[mappedIndex]->processLevel();
					
				}
				
				comm.waitAll();
				
				
				//// clean-up buffers and remove terminated algorithms from _traversals
				if(this->verbose()) {
					Express::Instance().logger().os() << comm << " Cleaning up " << std::endl;
				}
				
				for(TraversalIter it = _traversals.begin(); it != _traversals.end(); /* inside loop */) {
				if((*it)->terminated()) {
					if(this->verbose()) Express::Instance().logger().os() << comm << " " << (*it)->getRank() << " terminated " << std::endl;
						//free unused memory
					_sendBuffers[(*it)->getRank()].clear();
					_recvBuffers[(*it)->getRank()].clear();

					if(this->verbose()) Express::Instance().logger().os() << "Removed traversal" << std::endl;
					it = _traversals.erase(it);

				} else {
						//reset read/write position without deallocating memory
					_sendBuffers[(*it)->getRank()].resetOffset();
					_recvBuffers[(*it)->getRank()].resetOffset();
					++it;
				}
			}
		}


		if(this->verbose() && comm.isRoot()) {
			Express::Instance().logger().os() << "[Status] Middle-phase detection END" << std::endl;
		}


		if(this->verbose()) _stats.describe(Express::Instance().logger().os());
			//END: Middle-phase detection

		comm.barrier();
		return true;
	}


	void clear()
	{
//		comm.clear();
		_traversals.clear();
		_recvBuffers.clear();
		_sendBuffers.clear();
		_stats.clear();
	}

	SynchLookUpTableBuilder()
	{}


private:
	typedef cutk::shared_ptr< TraversalAlgorithm<Tree> > TraversalAlgorithmPtr;
	typedef std::vector<TraversalAlgorithmPtr> TraversalList;
		// typedef express::Array<TraversalAlgorithmPtr, express::Resizable> TraversalList;
	typedef typename TraversalList::iterator TraversalIter;
		// typedef typename TraversalList::reverse_iterator TraversalRIter;

	TraversalList _traversals;
	express::Array<InputBuffer> _recvBuffers;
	express::Array<OutputBuffer> _sendBuffers;
	cutk::shared_ptr< BoundSynchronize<typename Tree::Traits> >  _boundSynchronize;



	class BuilderStats : public cutk::Describable {
	public:
		SizeType nRelatedProcs;
		SizeType nLevels;


		BuilderStats()
		: nRelatedProcs(0), nLevels(0)
		{}

		void clear()
		{
			nRelatedProcs = 0;
			nLevels = 0;
		}

		void describe(std::ostream &os) const
		{
			os << "NReleatedProcs: " << nRelatedProcs << "\n";
			os << "NLevels: " 		 << nLevels 	  << "\n";
		}
	};

	BuilderStats _stats;
};
}

#endif //CUTLIBPP_SYNCH_LOOK_UP_TABLE_BUILDER_H
#endif //WITH_MPI

