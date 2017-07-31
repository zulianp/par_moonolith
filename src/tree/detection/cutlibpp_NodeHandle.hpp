#ifndef CUTLIBPP_NODE_HANDLE_H
#define CUTLIBPP_NODE_HANDLE_H 



#include "cutlibpp_Base.hpp"
#include "cutk_CheckStream.hpp"
#include "cutlibpp_ForwardDeclarations.hpp"

namespace cutlibpp {
	class NodeHandle : public cutk::Serializable {
	public:
		SizeType _id;

		NodeHandle(const SizeType id = NullId())
		: _id(id)
		{}

		operator SizeType() const
		{
			return _id;
		}

		inline static SizeType NullId() 
		{
			return -1;
		}

		bool isNull() const 
		{
			return _id == NullId();
		}

		void read(cutk::InputStream &is)
		{
			CHECK_STREAM_READ_BEGIN("NodeHandle", is);
			is >> _id;
			CHECK_STREAM_READ_END("NodeHandle", is);
		}

		void write(cutk::OutputStream &os) const
		{
			CHECK_STREAM_WRITE_BEGIN("NodeHandle", os);
			os << _id;
			CHECK_STREAM_WRITE_END("NodeHandle", os);
		}

		inline SizeType id() const
		{
			return _id;
		}
	};
}

#endif //CUTLIBPP_NODE_HANDLE_H

