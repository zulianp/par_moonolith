#ifndef CUTLIBPP_N_TREE_WITH_TAGS_BOUND_SYNCHRONIZE_H
#define CUTLIBPP_N_TREE_WITH_TAGS_BOUND_SYNCHRONIZE_H 

#include "cutlibpp_NTreeBoundSynchronize.hpp"

namespace cutlibpp {
	template<class Tree>
	class NTreeWithTagsBoundSynchronize : public NTreeBoundSynchronize<Tree> {
	public:
		typedef typename Tree::Traits Traits;
		typedef typename Traits::Bound Bound;

		virtual bool hasStaticSerialSize() const CUTK_OVERRIDE
		{
			return false;
		}

		/////////////////////////////////////////////////////////////////////////////////////
		virtual bool readMergeFor(const SizeType rank, cutk::InputStream &is) CUTK_OVERRIDE
		{
            CHECK_STREAM_READ_BEGIN("NTreeWithTagsBoundSynchronize::{writeLocal|readMergeFor}", is);

			if(!NTreeBoundSynchronize<Tree>::readMergeFor(rank, is)) {
				assert(false);
                std::cerr << "[Error] failed to read " << std::endl;
				return false;
			}

			std::vector<SizeType> remoteTags;
			SizeType nTags;
			is >> nTags;

			if(nTags) {
                assert(nTags > 0);
				remoteTags.resize(nTags);
				is.read(remoteTags.begin(), remoteTags.end());
			}

            CHECK_STREAM_READ_END("NTreeWithTagsBoundSynchronize::{writeLocal|readMergeFor}", is);

			if(!this->intersecting(rank)) return true;

            if(_predicate) {
                this->setIntersecting(rank, _predicate->tagsAreRelated(_tags.begin(), _tags.end(), remoteTags.begin(),
                                                                       remoteTags.end()));
            } else {
                assert(_predicate);
                std::cerr << "[Error] No predicate provided... (not handled)" << std::endl;
            }
			return true;
		}

		virtual bool writeLocal(cutk::OutputStream &os) const CUTK_OVERRIDE
		{

			CHECK_STREAM_WRITE_BEGIN("NTreeWithTagsBoundSynchronize::{writeLocal|readMergeFor}", os);

			if(!NTreeBoundSynchronize<Tree>::writeLocal(os)) {
				assert(false);
				std::cerr << "[Error] NTreeWithTagsBoundSynchronize::writeLocal Should never happen" << std::endl;
				return false;
			}

			SizeType nTags = _tags.size();
			os << nTags;
			os.write(_tags.begin(), _tags.end());

			CHECK_STREAM_WRITE_END("NTreeWithTagsBoundSynchronize::{writeLocal|readMergeFor}", os);
			return true;
		}


		virtual void initialize(const Node<Traits> &root, const SizeType nProcs) CUTK_OVERRIDE
		{
			NTreeBoundSynchronize<Tree>::initialize(root, nProcs);
			_tags = root.tags();
		}

		NTreeWithTagsBoundSynchronize(const cutk::shared_ptr<Predicate> &predicate)
		:_predicate(predicate)
		{}

	private:
		std::vector<SizeType> _tags;
		cutk::shared_ptr<Predicate> _predicate;
	};
}


#endif //CUTLIBPP_N_TREE_WITH_TAGS_BOUND_SYNCHRONIZE_H

