#ifndef MOONOLITH_BROAD_PHASE_DETECTOR_HPP
#define MOONOLITH_BROAD_PHASE_DETECTOR_HPP

#include "moonolith_verbose_object.hpp"
#include "moonolith_predicate.hpp"
#include "moonolith_bound_synchronize.hpp"

#include <iostream>

namespace moonolith {

	template<class Tree> 
	class BroadPhaseDetector : public VerboseObject {
	public:
		bool detect(Communicator &comm, Tree &tree, BoundSynchronize<typename Tree::Traits> &bound_synchronize) const
		{
			assert(!comm.has_pending_requests());

			if(comm.is_alone()) {
				if(this->verbose() && comm.is_root()) {
					moonolith::logger().os() << "[Status] algorithm not run for single process" << std::endl;
				}
				
				return false;
			}
			
			if(this->verbose() && comm.is_root()) {
				moonolith::logger().os() << comm << "[Status] Broad-phase detection BEGIN" << std::endl;
			}
			
			//Exchange top level information
			OutputBuffer os;
			bound_synchronize.initialize(*tree.getRoot(), comm.size());
			bound_synchronize.write_local(os);

			if(bound_synchronize.has_static_serial_size()) {
				if(this->verbose() && comm.is_root()) {
					moonolith::logger().os() << comm << "[Status] Using static size bound synch" << std::endl;
				}

				InputBuffer is;
				is.reserve(os.size() * comm.size());
				comm.allGather(os.pointer(), is.pointer(), os.size());

				for(Integer rank = 0; rank < comm.size(); ++rank) {
					bound_synchronize.read_merge_for(rank, is);
				}

			} else {
				if(this->verbose() && comm.is_root()) {
					moonolith::logger().os() << comm << "[Status] Using dynamic size bound synch" << std::endl;
				}

				std::vector<InputBuffer> recvBuffers;
				comm.unstructured_all_gather(os, recvBuffers, false);

				const Integer nIncoming = comm.size() - 1;
				for(Integer i = 0; i < nIncoming; ++i) {
					Integer rank, index;
					while (!comm.test_recv_any( &rank, &index )) {}
						InputBuffer &is(recvBuffers[rank]);

					bound_synchronize.read_merge_for(rank, is);
				}

				comm.wait_all();
				comm.clear();
			}

			if(this->verbose()) { bound_synchronize.describe(moonolith::logger().os()); }

			int ok = tree.expand_bound(bound_synchronize.global_bound());
			tree.finalize();

            comm.all_reduce(&ok, 1, MPIMax());

			if(!ok) {
				//should never happen
				std::cerr << "[Error] Bound expansion unsuccessfull" << std::endl;
				assert(false);
				return false;
			}

			return true;
		}
	};

}

#endif //MOONOLITH_BROAD_PHASE_DETECTOR_HPP
