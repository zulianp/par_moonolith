#ifndef CUTLIBPP_LOAD_BALANCER_HPP
#define CUTLIBPP_LOAD_BALANCER_HPP 

#include "cutlibpp_NodeAndProcCollector.hpp"

namespace cutlibpp {
	
	template<class Tree>
	class LoadBalancer {
	public:

        void setUseLinearCost(const bool useLinear)
        {
            _useLinear = useLinear;
        }

		SizeType cost(const SizeType weight1, const SizeType weight2)
		{
            if(_useLinear) {
                return weight1 + weight2;
            } else {
                return weight1 * weight2;
            }
		}

		///@bried Given a tree and a look up table returns an array assigning local cells to processes
		bool balance(express::Communicator &comm, Tree &tree, WorkTable &table)
		{
			//Compute local weights for each tree-node pairs (also self intersecting nodes)
			//Serialize them in a sorted way such that the ordering matches for both processes owning the node
			//Communicate and compute quadratic weights
			//create jobs for only one instance of the pairs'
			//Partitioning algotrithm as in the paper: Bottom-up construction and 2:1 balance refinement of linear octrees in parallel linear octrees in parallel
			using namespace express;

			table.sortWork(tree);

			if(comm.isAlone()) {
                for(auto &w : table.work()) {
                    w->setWorker(0);
                }
                return true;
            }


			Array< Array<SizeType, Resizable> > is(comm.size());
			Array< Array<SizeType, Resizable> > os(comm.size());

			const auto &work = table.work();
			SizeType n = 0;
			for(const auto &w : work) {
				os[w->getRank()].push_back( tree.getNode(w->getNode())->getGlobalHandle() );
				os[w->getRank()].push_back( w->nElements() );
				n += 2;
			}

			// SynchDescribe(os, comm, std::cout);


			comm.clear();
			for(SizeType r = 0; r < os.size(); ++r) {
				if(os[r].empty() || r == comm.rank()) continue;

				is[r].resize(os[r].size());
				comm.iSend(os[r].rawPtr(), os[r].size(), r, r);
				comm.iRecv(is[r].rawPtr(), is[r].size(), r, comm.rank());
			}

			comm.waitAll();
			
			WorkTable::WorkArray workPtrs;
			Array<SizeType, Resizable> weights;
			weights.reserve(n);
			workPtrs.reserve(n);
			// delegated.reserve(n/2);
			Array<WorkTable::WorkArray> delegated(comm.size()); 


			Array<SizeType> procoffset(comm.size());
			procoffset.allSet(0);


			for(const auto &w : work) {
				const SizeType r = w->getRank();
				const SizeType i = procoffset[r];

                SizeType weight = 0;
                if(r == comm.rank()) {
                    weight = cost(w->nElements(), w->nElements());
                } else {
                    const auto &in = is[r];
                    const auto &out = os[r];
                    const SizeType nodeId = in[i];
                    weight = cost(in[i + 1], out[i + 1]);
                }

                if(weight != 0) {
					CUTK_ASSERT( r == w->getRank());
					if(r >= comm.rank()) {
						weights.push_back(weight);
						workPtrs.push_back(w);
					} else {
						delegated[r].push_back(w);
					}
				}
				procoffset[r] += 2;
			}

			is.clear();
			os.clear();

			// SynchDescribe(weights, comm, std::cout);
			// SynchDescribe(globalIds, comm, std::cout);

			Array<SizeType> cumSum(weights.size());
			comm.vCumSum(weights.rawPtr(), cumSum.rawPtr(), weights.size());

			SizeType total = 0;
			if(!cumSum.empty()) {
				total = cumSum.back();
			}

			if(total < 0) {
				std::cerr << "[Error] Integer overflow" << std::endl;
			}

			comm.allReduce(&total, 1, express::MPIMax());


			const SizeType average = total/double(comm.size());
			const SizeType modulo  = total % comm.size();
			

			Array<SizeType> node2proc;
			SizeType offset = 0;
			if(!weights.empty()) {
				node2proc.resize(cumSum.size());
				node2proc.allSet(comm.rank());

				// SizeType offset = 0;
				for(SizeType r = 0; r < comm.size(); ++r) {
					const SizeType p = r+1;

					SizeType lowbo = 0;
					SizeType upbo = 0;
					if(p <= modulo) {
						lowbo = (p - 1) * (average + 1);
						upbo  = p * (average + 1);
					} else { 
						lowbo = (p - 1) * average + modulo;
						upbo  = p * average + modulo;
					}

					for(; offset < node2proc.size(); ++offset) {
						if(lowbo <= cumSum[offset] && cumSum[offset] <= upbo) {
							node2proc[offset] = r;
						} else //if( cumSum[offset] > upbo) 
						{
							break;
						}
					}
				}
			}

			const static int TUPLE_SIZE = 3;

			os.resize(comm.size());
			for(SizeType i = 0; i < node2proc.size(); ++i) {
				auto w = workPtrs[i];
				const SizeType nodeId = tree.getNode(w->getNode())->getGlobalHandle();
				const SizeType rank = w->getRank();
				const SizeType worker = node2proc[i];
				const SizeType weight = weights[i];

				w->setWorker(worker);
				w->setWeight(weight);

                if(rank == comm.rank()) continue;

				//TUPLE_SIZE
				os[rank].push_back(nodeId);
				os[rank].push_back(worker);
				os[rank].push_back(weight);
			}

			for(SizeType i = 0; i < comm.size(); ++i) {
				if(os[i].empty()) continue;
				comm.iSend(os[i].rawPtr(), os[i].size(), i, i);
			}
			
			Array<SizeType> incoming(comm.size());
			incoming.allSet(0);

			for(SizeType r = 0; r < comm.size(); ++r) {
				auto &delegatedToR = delegated[r];
				for(SizeType i = 0; i < delegatedToR.size(); ++i) {
					auto w = delegatedToR[i];
					const SizeType rank = w->getRank();
					incoming[rank] += TUPLE_SIZE;
				}
			}

			is.resize(comm.size());
			for(SizeType i = 0; i < incoming.size(); ++i) {
				if(!incoming[i]) continue;

				is[i].resize(incoming[i]);
				comm.iRecv(is[i].rawPtr(), incoming[i], i, comm.rank());
			}


			/////////////////////////////////////////////////////////////////////////
			table.work() = std::move(workPtrs);
			/////////////////////////////////////////////////////////////////////////

			comm.waitAllRecv();

			for(SizeType r = 0; r < is.size(); ++r) {
				if(is[r].empty()) continue;

				auto &input = is[r];
				auto &delegatedToR = delegated[r];

				SizeType delegatedIndex = 0;
				for(SizeType k = 0; k < input.size(); k += TUPLE_SIZE) {
					const SizeType nodeId = input[k];
					const SizeType worker = input[k+1];
					const SizeType weight = input[k+2];
					auto w = delegatedToR[delegatedIndex];

					CUTK_ASSERT(tree.getNode(w->getNode())->getGlobalHandle() == nodeId);
					CUTK_ASSERT(w->getRank() == r);

					w->setWorker(worker);
					w->setWeight(weight);

					delegatedIndex++;

					table.work().push_back(w);
				}	
			}

			comm.waitAllSend();
			// SynchDescribe(node2proc, comm, std::cout);
			// table.synchDescribe(comm, std::cout);
			return false;
		}

        LoadBalancer()
                : _useLinear(false){}

    private:
        bool _useLinear;
	};
}

#endif //CUTLIBPP_LOAD_BALANCER_HPP

