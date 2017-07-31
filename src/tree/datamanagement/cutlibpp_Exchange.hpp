#ifndef CUTLIBPP_EXCHANGE_H
#define CUTLIBPP_EXCHANGE_H 

#include "express_Communicator.hpp"
#include "cutlibpp_LookUpTable.hpp"

namespace cutlibpp {

	template<class Tree>
	class Exchange {
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Tree::Node Node;
		typedef typename Traits::DataType DataType;

		Exchange(const cutk::shared_ptr<LookUpTable> &table, const express::Communicator &comm = express::Communicator())
		: _comm(comm), _luTable(table)
		{}

		template<class Resources>
		bool apply(const Tree &tree, Resources &resources)
		{
			typedef std::set<DataHandle> DataHandleSet;


			express::Array<InputBuffer> recvBuffers(_comm.size());
			express::Array<OutputBuffer> sendBuffers(_comm.size());



			for(SizeType d = 0; d < _luTable->data2Proc().size(); ++d) {
				for(auto r : _luTable->data2Proc()[d]) {
					if(r == _comm.rank()) continue;

					OutputBuffer &os = sendBuffers[r];
					os << tree.getData(DataHandle(d));
				}
			}

			const SizeType nConnections = _comm.iSendRecvAll(sendBuffers, recvBuffers);
			resources.resize(_comm.size());
			
			for(SizeType i = 0; i < nConnections; ++i) {
				SizeType rank, index;
				while (!_comm.testRecvAny( &rank, &index )) {}
				InputBuffer &is(recvBuffers[rank]);
				while(is.good()) {
					DataType d;
					is >> d;
					resources[rank].push_back(std::move(d));
				}
			}

			_comm.waitAll();
			return true;
		}


		template<class LocalResources, class RemoteResources>
		bool apply(const Tree &tree, const LocalResources &localResources, RemoteResources &remoteResources)
		{
			typedef std::set<DataHandle> DataHandleSet;

			express::Array<InputBuffer> recvBuffers(_comm.size());
			express::Array<OutputBuffer> sendBuffers(_comm.size());

			for(SizeType d = 0; d < _luTable->data2Proc().size(); ++d) {
				for(auto r : _luTable->data2Proc()[d]) {
					if(r == _comm.rank()) continue;

					OutputBuffer &os = sendBuffers[r];
					os << localResources[d];
				}
			}

			const SizeType nConnections = _comm.iSendRecvAll(sendBuffers, recvBuffers);
			remoteResources.resize(_comm.size());
			
			for(SizeType i = 0; i < nConnections; ++i) {
				SizeType rank, index;
				while (!_comm.testRecvAny( &rank, &index )) {}
				InputBuffer &is(recvBuffers[rank]);
				while(is.good()) {
					typename RemoteResources::value_type::value_type d;
					is >> d;
					remoteResources[rank].push_back(std::move(d));
				}
			}

			_comm.waitAll();
			return true;
		}

	private:
		express::Communicator _comm;
		cutk::shared_ptr<LookUpTable> _luTable;

	};
}


#endif //CUTLIBPP_EXCHANGE_H
