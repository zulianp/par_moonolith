#ifndef CUTLIBPP_NTREE_WITH_TAGS_MATCH_H
#define CUTLIBPP_NTREE_WITH_TAGS_MATCH_H 

#include "cutlibpp_NTreeWithSpanMatch.hpp"
#include "cutlibpp_Node.hpp"
#include "cutlibpp_Leaf.hpp"
#include "cutlibpp_Branch.hpp"
#include "cutlibpp_Predicate.hpp"

namespace cutlibpp {
	template<class Tree>
	class NTreeWithTagsMatch : public NTreeWithSpanMatch<Tree> {
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Traits::DataType DataType;
		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Branch<Traits> Branch;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::Root<Traits> Root;
		
		
		virtual bool match(Node &node) const
		{
			if(_predicate) {
				SizeType objTag = tag(this->obj());

				bool related = false;
				for(auto t : node.tags()) {
					if(_predicate->tagsAreRelated(objTag, t)) {
						related = true;
						break;
					}
				}

				if(!related) return false;
			}

			return this->obj().getBound().intersects(node.getBound());
		}

		template<class Object>
		const SizeType tag(const Object &obj) const
		{
			return this->obj().tag();
		}

		template<class Object>
		const SizeType tag(const cutk::shared_ptr<Object> &obj) const
		{
			return this->obj()->tag();
		}

		virtual bool match(DataType &object) const 
		{
			return NTreeWithSpanMatch<Tree>::match(object) && _predicate->tagsAreRelated(this->obj().tag(), object.tag());
		}

		NTreeWithTagsMatch(const DataType &obj, const cutk::shared_ptr<Predicate> &predicate)
		: NTreeWithSpanMatch<Tree>(obj), _predicate(predicate)
		{}

	private:
		cutk::shared_ptr<Predicate> _predicate;
	};
}


#endif //CUTLIBPP_NTREE_WITH_TAGS_MATCH_H


