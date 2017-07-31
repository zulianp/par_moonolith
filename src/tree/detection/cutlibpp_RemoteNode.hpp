#ifndef CUTLIBPP_RemoteNode_H
#define CUTLIBPP_RemoteNode_H 

#include "cutlibpp_Base.hpp"
#include "cutlibpp_ForwardDeclarations.hpp"
#include "cutlibpp_NodeHandle.hpp"
#include "cutlibpp_Predicate.hpp"

namespace cutlibpp {
	template<class Node>
	class RemoteNode : public cutk::Serializable
	//, 
	//				   public cutk::Describable 
	{
	public:
		typedef typename Node::Traits::DataType DataType;
		virtual ~RemoteNode() {}
		
		///@brief override if more discrimination is needed 
		virtual bool match(const Node &node) const
		{
			CUTK_UNUSED(node);
			return true;
		}

		virtual bool match(const DataType &data) const
		{
			CUTK_UNUSED(data);
			return true;
		}

		inline bool isEmpty() const
		{
			return _isEmpty;
		}

		inline bool canRefineSearch() const
		{
			return _canRefineSearch;
		}

		inline NodeHandle getHandle() const
		{
			return _handle;
		}

		virtual void write(cutk::OutputStream &os) const
		{
			CHECK_STREAM_WRITE_BEGIN("RemoteNode", os);

			os << _handle;
			os << _canRefineSearch;
			os << _isEmpty;
			os << _size;

			CHECK_STREAM_WRITE_END("RemoteNode", os);
		}

		virtual void read(cutk::InputStream &is)
		{
			CHECK_STREAM_READ_BEGIN("RemoteNode", is);

			is >> _handle;
			is >> _canRefineSearch;
			is >> _isEmpty;
			is >> _size;

			CHECK_STREAM_READ_END("RemoteNode", is);
		}

		virtual void initialize(const Node &node, const bool canRefineSearch)
		{
			_handle = node.getHandle();
			_canRefineSearch = canRefineSearch;
			_isEmpty = node.isEmpty();
			_size = node.size();
		}

		virtual void describe(std::ostream &os) const
		{
			os << "Handle: " 			<< _handle.id() 	<< "\n";
			os << "CanRefineSearch: " 	<< _canRefineSearch	<< "\n";
			os << "IsEmpty: " 			<< _isEmpty			<< "\n";
			os << "Size: " << _size << "\n";
		}

		RemoteNode()
		: _handle(), _canRefineSearch(false), _isEmpty(true), _size(0)
		{}

	private:
		NodeHandle _handle;
		bool _canRefineSearch, _isEmpty;
		SizeType _size;
	};


	template<class Node>
	class RemoteNodeWithBounds : public RemoteNode<Node> {
	public:
		typedef typename Node::Traits::DataType DataType;
		typedef typename Node::Bound Bound;


		virtual bool match(const Node &node) const
		{
			const bool res = _bound.intersects(node.getBound());
			return res;
		}
		
		virtual void write(cutk::OutputStream &os) const
		{
			CHECK_STREAM_WRITE_BEGIN("RemoteNodeWithBounds", os);

			RemoteNode<Node>::write(os);
			if(!this->isEmpty())
				os << _bound;
			
			CHECK_STREAM_WRITE_END("RemoteNodeWithBounds", os);
		}

		virtual void read(cutk::InputStream &is)
		{
			CHECK_STREAM_READ_BEGIN("RemoteNodeWithBounds", is);

			RemoteNode<Node>::read(is);
			if(!this->isEmpty())
				is >> _bound;

			CHECK_STREAM_READ_END("RemoteNodeWithBounds", is);
		}

		virtual void initialize(const Node &node, const bool canRefineSearch)
		{
			RemoteNode<Node>::initialize(node, canRefineSearch);
			_bound = node.getBound();
		}

		virtual void describe(std::ostream &os) const
		{
			RemoteNode<Node>::describe(os);
			//Other usefull descriptions?
		}

		virtual bool match(const DataType &data) const
		{
			return data.getBound().intersects(_bound);
		}
		
		inline const Bound &getBound() const
		{
			return _bound;
		}

	private:
		Bound _bound;
	};

	template<class Node>
	class RemoteNodeWithTags : public RemoteNodeWithBounds<Node> {
		public:
			typedef typename Node::Traits::DataType DataType;

			virtual bool match(const Node &node) const
			{
				return RemoteNodeWithBounds<Node>::match(node) && 
					   _predicate->tagsAreRelated(node.tags().begin(), node.tags().end(), 
					   							 _tags.begin(), _tags.end());
			}
			
			virtual void write(cutk::OutputStream &os) const
			{
				CHECK_STREAM_WRITE_BEGIN("RemoteNodeWithBounds", os);

				RemoteNodeWithBounds<Node>::write(os);
		
				SizeType nTags = _tags.size();
				os << nTags;
				os.write(_tags.begin(), _tags.end());

				CHECK_STREAM_WRITE_END("RemoteNodeWithBounds", os);
			}

			virtual void read(cutk::InputStream &is)
			{
				CHECK_STREAM_READ_BEGIN("RemoteNodeWithBounds", is);

				RemoteNodeWithBounds<Node>::read(is);
				
				SizeType nTags;
				is >> nTags;
				if(nTags) {
					_tags.resize(nTags);
					is.read(_tags.begin(), _tags.end());
				}

				CHECK_STREAM_READ_END("RemoteNodeWithBounds", is);
			}

			virtual void initialize(const Node &node, const bool canRefineSearch)
			{
				RemoteNodeWithBounds<Node>::initialize(node, canRefineSearch);
				_tags = node.tags();
			}

			virtual void describe(std::ostream &os) const
			{
				RemoteNodeWithBounds<Node>::describe(os);
				//Other usefull descriptions?
			}

			virtual bool match(const DataType &data) const
			{
				return RemoteNodeWithBounds<Node>::match(data) && _predicate->tagsAreRelated(data.tag(), _tags.begin(), _tags.end());
			}

			RemoteNodeWithTags(const cutk::shared_ptr<Predicate> &predicate)
			: _predicate(predicate)
			{}

		public:
			std::vector<SizeType> _tags;
			cutk::shared_ptr<Predicate> _predicate;
	};
}



#endif //CUTLIBPP_RemoteNode_H