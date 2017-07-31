#ifndef CUTLIBPP_NODE_H
#define CUTLIBPP_NODE_H 

#include "cutlibpp_Base.hpp"
#include "cutlibpp_ForwardDeclarations.hpp"
#include "cutlibpp_NodeHandle.hpp"
#include "cutlibpp_NavigatorOption.hpp"
#include "cutlibpp_DataHandle.hpp"
#include <vector>

namespace cutlibpp {

	template<class _Traits> 
	class Node : public cutk::Describable {
	private:
		typedef express::Array<DataHandle, express::Resizable> DataContainer;
	public:
		typedef _Traits Traits;
		typedef typename Traits::Bound Bound;
		typedef typename DataContainer::const_iterator ConstDataIter;

		inline ConstDataIter dataBegin()
		{
			return _data.begin();
		}

		inline ConstDataIter dataEnd()
		{
			return _data.end();
		}

		inline void setHandle(const NodeHandle &handle)
		{
			_handle = handle;
		}

		const NodeHandle &getHandle() const
		{
			return _handle;
		}

		inline const Bound &getBound() const
		{
			return _bound;
		}

		inline Bound &getBound()
		{
			return _bound;
		}

		inline void setBound(const Bound &bound)
		{
			_bound = bound;
		}

		inline SizeType getLevel() const
		{
			return _level;
		}

		inline void setLevel(const SizeType level)
		{
			_level = level;
		}

		inline NodeHandle getParent() const
		{
			return _parent;
		}

		inline void setParent(const NodeHandle &parent)
		{
			_parent = parent;
		}

		inline SizeType getPositionInParent() const
		{
			return _positionInParent;
		}

		inline void setPositionInParent(const SizeType positionInParent)
		{
			_positionInParent = positionInParent;
		}

		virtual NavigatorOption accept(Visitor<Traits> &visitor, TreeMemory<Traits> &memory) = 0;
		// {
		// 	return visitor.visit(*this, memory);
		// }

		virtual bool isEmpty() const = 0;
		virtual bool isRoot() const { return false; }
		virtual bool isBranch() const { return false; }
		virtual bool isLeaf() const { return false; }
		virtual bool isVisitable() const = 0;


		inline NodeHandle getGlobalHandle() const
		{
			return _globalHandle;
		}
	
		inline void setGlobalHandle(const NodeHandle &handle)
		{
			_globalHandle = handle;
		}
		
		virtual std::string getClass() const
		{
			return "Node";
		}

		virtual void clear()
		{
			_data.clear();
			_handle = NodeHandle();
			_parent = NodeHandle();
			_bound.clear();
			_level = -1;
			_positionInParent = -1;
			_tags.clear();
		}

		virtual void describe(std::ostream &os) const
		{
			os << getClass() << "\n";
			os << "Handle: " << _handle << "\n";
			os << "GlobalHandle: " << _globalHandle << "\n";
			os << "Parent: " << _parent << "\n";
			os << "Level: "  << _level  << "\n";
			os << "|Data|: " << _data.size() << "\n";

			if(!_tags.empty()) {
				os << "Tags:";
				for(auto t : _tags) {
					os << " " << t;
				}

				os << "\n";
			}
		}

		virtual void copyMetaState(const Node &other)
		{
			_handle = other._handle;
			_parent = other._parent;
			_level = other._level;
			_bound = other._bound;
			_globalHandle = other._globalHandle;
			_tags = other._tags;
		}

		virtual void insert(const DataHandle &handle)
		{
			CUTK_ASSERT(!_immutable);
			_data.push_back(handle);
		}

		inline SizeType size() const
		{
			return _data.size();
		}

		inline bool hasData() const
		{
			return !_data.empty();
		}

		CUTK_DEBUG(
			void makeImmutable()
			{
				_immutable = true;
			}
		);

		Node()
		{
			CUTK_DEBUG( _immutable = false );
		}

		std::vector<SizeType> &tags()
		{
			return _tags;
		}

		const std::vector<SizeType> &tags() const
		{
			return _tags;
		}

		inline bool hasTag(const SizeType tag) const 
		{
			return std::find (tags().begin(), tags().end(), tag) != tags().end();
		}

	private:
		DataContainer _data;
		
		NodeHandle _handle;
		NodeHandle _parent;
		NodeHandle _globalHandle;

		Bound _bound;

		SizeType _level;
		SizeType _positionInParent;


		CUTK_DEBUG( bool _immutable );

		std::vector<SizeType> _tags;
	};
}

#endif //CUTLIBPP_NODE_H



