#ifdef WITH_MPI

#ifndef CUTLIBPP_ASYNCH_LOOK_UP_TABLE_BUILDER_H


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
	class AsynchLookUpTableBuilder : public LookUpTableBuilder<Tree> {
	public:
		void setBoundSynchronize(const cutk::shared_ptr< BoundSynchronize<typename Tree::Traits> > &boundSynchronize)
		{
			_boundSynchronize = boundSynchronize;
		}
		
		cutk::shared_ptr< BoundSynchronize<typename Tree::Traits> > getBoundSynchronize()
		{
			return _boundSynchronize;
		}

		enum CommStatus {
			UNDEFINED = 0,
			POSTED = 1,
			RESOLVED = 2
		};

		struct TraversalData {
			InputBuffer is;
			OutputBuffer os;
			cutk::shared_ptr< TraversalAlgorithm<Tree> > algorithm;
			SizeType currentLevel;
			CommStatus postedSend;
			CommStatus postedRecv;

			inline bool levelComplete() const
			{
				return postedSend == RESOLVED && postedRecv == RESOLVED;
			}

			void ifLevelCompleteIncrementLevel()
			{
				if(levelComplete()) {
					++currentLevel;
				}
			}

			explicit TraversalData(const cutk::shared_ptr< TraversalAlgorithm<Tree> >  &algorithm)
			: algorithm(algorithm), currentLevel(0), postedSend(UNDEFINED), postedRecv(UNDEFINED)
			{}
		};
		
		bool buildFor(express::Communicator &comm, Tree &tree, const cutk::shared_ptr<LookUpTable> &lookUpTable)
		{
			using express::Express;

			if(comm.isAlone()) return true;

            assert(!comm.hasPendingRequests());
			clear();

			if(this->verbose()) {
				if(comm.isRoot()) std::cout << "Using AsynchLookUpTableBuilder" << std::endl;
			}

			if(!_boundSynchronize) {
				_boundSynchronize = tree.mutatorFactory()->newBoundSynchronize();
			}

			BroadPhaseDetector<Tree> bpDetector;
            bpDetector.setVerbose(this->verbose());

			if(!bpDetector.detect(comm, tree, *_boundSynchronize)) {
				return false;
			}

			_traversals.resize(comm.size());
			for(SizeType rank = 0; rank < comm.size(); ++rank) {
					//Skip self
				if(rank == comm.rank()) continue;
				
				if(_boundSynchronize->intersecting(rank)) {
					_stats.nRelatedProcs++;
					cutk::shared_ptr< TraversalAlgorithm<Tree> > t = this->newTraversalAlgorithm(tree, rank, lookUpTable); CUTK_ASSERT(t);
					_traversals[rank] = cutk::make_shared<TraversalData>(t);
				}
			}

			if(this->verbose()) express::RootDescribe("[Status] Broad-phase detection END", comm, Express::Instance().logger().os());
			
			////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
			std::vector<SizeType> readyToSend;
			for(auto t : _traversals) {
				if(t) readyToSend.push_back(t->algorithm->getRank());
			}

			bool finished = _stats.nRelatedProcs == 0;

			SizeType sendToComplete = 0;
			SizeType recvToPost = 0;
			SizeType recvToComplete = 0;
			SizeType nToTerminate = readyToSend.size();

			while(!finished) {
				finished = true;
				//Send all avaiable infor
				for(auto ready : readyToSend) {
					CUTK_ASSERT(_traversals[ready]);

					TraversalData &d = *_traversals[ready];
					CUTK_ASSERT(d.postedSend == UNDEFINED);

					const SizeType rank = d.algorithm->getRank();

					d.os.clear();
					d.algorithm->writeNextLevel(d.os);
					if(this->verbose()) {
						Express::Instance().logger().os() << comm <<  " sending at " << rank << " in level " << d.currentLevel << std::endl;
					}
					comm.iSend(d.os, rank, d.currentLevel);
					d.postedSend = POSTED;
					++sendToComplete;
					 //for each send one recv incoming 
					++recvToPost;
					++recvToComplete;
				}

				readyToSend.clear();

				typedef express::Communicator::Activity Activity;
				Activity a;
				SizeType completed = -1;
				while(a.type == Activity::NONE) {
					a = comm.testActivity<cutk::byte>();

					if(this->verbose() && a.type != Activity::NONE) a.describe(Express::Instance().logger().os());

					switch(a.type) {
						case Activity::PROBE: 
						{
							CUTK_ASSERT(_traversals[a.rank]);

							if(!_traversals[a.rank]) {
								std::cout << comm << " !_traversals[a.rank] is null for: " << a.rank << std::endl;
								continue;
							}
					
							TraversalData &d = *_traversals[a.rank];

							if(!d.postedRecv) {
								CUTK_ASSERT(d.postedRecv == UNDEFINED);
								// CUTK_ASSERT_EQUAL(a.tag, d.currentLevel);

								//ignore tags that are not related to the level traversal
								if(a.tag != d.currentLevel) continue;

								d.is.clear();
								d.is.reserve(a.size);
								comm.iRecv(d.is.rawPtr(), a.size, a.rank, d.currentLevel);
								d.postedRecv = POSTED;
								--recvToPost;
							}

							break;
						}

						case Activity::RECV_COMPLETE: 
						{
							CUTK_ASSERT(_traversals[a.rank]);
							TraversalData &d = *_traversals[a.rank];
							d.algorithm->readNextLevel(d.is);

							CUTK_ASSERT(d.postedRecv == POSTED);

							d.postedRecv = RESOLVED;
							--recvToComplete;

							if(d.levelComplete()) {
								completed = a.rank;
							}

							break;
						}

						case Activity::SEND_COMPLETE: 
						{ 
							CUTK_ASSERT(_traversals[a.rank]);
							//finalizing send
							TraversalData &d = *_traversals[a.rank];

							CUTK_ASSERT(d.postedSend == POSTED);

							d.postedSend = RESOLVED;
							--sendToComplete;
							if(d.levelComplete()) {
								completed = a.rank;
							}

							break;
						}

						default: 
						{
							break;
						}
					}
				}

				if(completed != -1) {
					if(this->verbose()) Express::Instance().logger().os() << comm << " completed " << completed << std::endl;
					CUTK_ASSERT(!_traversals[completed]->algorithm->terminated());

					_traversals[completed]->algorithm->processLevel();
					_traversals[completed]->postedRecv = UNDEFINED;
					_traversals[completed]->postedSend = UNDEFINED;

					if(!_traversals[completed]->algorithm->terminated()) {
						_traversals[completed]->currentLevel += 1;
						readyToSend.push_back(completed);

						
					} else {
						_stats.nLevels = express::Math<SizeType>::Max(_stats.nLevels, _traversals[completed]->currentLevel+1);
						--nToTerminate;
						if(this->verbose()) Express::Instance().logger().os() << comm << " terminated traversal " << std::endl;
					}
				}

				if(this->verbose())  {
					Express::Instance().logger().os() << "Levels: ";
					for(auto t : _traversals) {
						if(t)
							Express::Instance().logger().os() << t->currentLevel << ", ";
					}

					Express::Instance().logger().os() << std::endl;
				}

				finished = nToTerminate == 0 && sendToComplete == 0 && recvToComplete == 0;
			}


			if(this->verbose() && comm.isRoot()) {
				Express::Instance().logger().os() << "[Status] Middle-phase detection END" << std::endl;
			}

			if(this->verbose()) { _stats.describe(Express::Instance().logger().os()); }
            comm.clear();
			return true;
		}


		void clear()
		{
			_traversals.clear();
			_stats.clear();
		}


		AsynchLookUpTableBuilder()
		{}


	private:
		typedef express::Array< cutk::shared_ptr<TraversalData>, express::Resizable > TraversalList;
		typedef typename TraversalList::iterator TraversalIter;


		TraversalList _traversals;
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
#define CUTLIBPP_ASYNCH_LOOK_UP_TABLE_BUILDER_H 
#endif //CUTLIBPP_ASYNCH_LOOK_UP_TABLE_BUILDER_H

#endif //WITH_MPI

