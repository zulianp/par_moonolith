#ifndef CUTLIBPP_BROAD_PHASE_DETECTOR_H
#define CUTLIBPP_BROAD_PHASE_DETECTOR_H 


#include "cutlibpp_Base.hpp"
#include "cutk_VerboseObject.hpp"
#include "cutlibpp_Predicate.hpp"
#include "cutlibpp_BoundSynchronize.hpp"


namespace cutlibpp {
	template<class Tree> 
	class BroadPhaseDetector : public cutk::VerboseObject {
	public:
		bool detect(express::Communicator &comm, Tree &tree, BoundSynchronize<typename Tree::Traits> &boundSynchronize) const
		{
			using namespace express;

			assert(!comm.hasPendingRequests());

			if(comm.isAlone()) {
				if(this->verbose() && comm.isRoot()) {
					Express::Instance().logger().os() << "[Status] algorithm not run for single process" << std::endl;
				}
				
				return false;
			}
			
			if(this->verbose() && comm.isRoot()) {
				Express::Instance().logger().os() << comm << "[Status] Broad-phase detection BEGIN" << std::endl;
			}
			
			//Exchange top level information
			OutputBuffer os;
			boundSynchronize.initialize(*tree.getRoot(), comm.size());
			boundSynchronize.writeLocal(os);

			if(boundSynchronize.hasStaticSerialSize()) {
				if(this->verbose() && comm.isRoot()) {
					Express::Instance().logger().os() << comm << "[Status] Using static size bound synch" << std::endl;
				}

				InputBuffer is;
				is.reserve(os.size() * comm.size());
				comm.allGather(os.pointer(), is.pointer(), os.size());

				for(SizeType rank = 0; rank < comm.size(); ++rank) {
					boundSynchronize.readMergeFor(rank, is);
				}

			} else {
				if(this->verbose() && comm.isRoot()) {
					Express::Instance().logger().os() << comm << "[Status] Using dynamic size bound synch" << std::endl;
				}

				express::Array<InputBuffer> recvBuffers;
				comm.unstructuredAllGather(os, recvBuffers, false);

				const SizeType nIncoming = comm.size()-1;
				for(SizeType i = 0; i < nIncoming; ++i) {
					SizeType rank, index;
					while (!comm.testRecvAny( &rank, &index )) {}
						InputBuffer &is(recvBuffers[rank]);

					boundSynchronize.readMergeFor(rank, is);
				}

				comm.waitAll();
				comm.clear();
			}

			if(this->verbose()) { boundSynchronize.describe(Express::Instance().logger().os()); }

			int ok = tree.expandBound(boundSynchronize.getGlobalBound());
			tree.finalize();

            comm.allReduce(&ok, 1, express::MPIMax());

			if(!ok) {
				//should never happen
				std::cerr << "[Error] Bound expansion unsuccessfull" << std::endl;
				CUTK_ASSERT(false);
				return false;
			}

			return true;
		}
	};
}

#endif //CUTLIBPP_BROAD_PHASE_DETECTOR_H
