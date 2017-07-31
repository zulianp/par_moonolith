#ifndef CUTLIBPP_PREDICATE_H
#define CUTLIBPP_PREDICATE_H

#include "cutk_CPP11Macros.hpp"
#include "cutlibpp_Base.hpp"

#include <set>

namespace cutlibpp {
    class Predicate {
    public:
        virtual ~Predicate() { }

        ///@brief allows for process wise discrimination, by default it is always true
        // virtual bool areRelated(const SizeType localRank, const SizeType remoteRank)  const
        // {
        // 	CUTK_UNUSED(localRank);
        // 	CUTK_UNUSED(remoteRank);
        // 	return true;
        // }

        virtual bool select(const SizeType tag) const {
            CUTK_UNUSED(tag);
            return true;
        }


        virtual bool areMasterAndSlave(const SizeType tag1, const SizeType tag2) const {
            CUTK_UNUSED(tag1);
            CUTK_UNUSED(tag2);
            return true;
        }

        ///@brief  simmetry must be true tagsAreRelated(tag1, tag2) == tagsAreRelated(tag2, tag1)
        virtual bool tagsAreRelated(const SizeType tag1, const SizeType tag2) const {
            CUTK_UNUSED(tag1);
            CUTK_UNUSED(tag2);
            return true;
        }

        template<class Iterator1, class Iterator2>
        bool tagsAreRelated(const Iterator1 &begin1, const Iterator1 &end1, const Iterator2 &begin2,
                            const Iterator2 &end2) const {
            for (Iterator1 it = begin1; it != end1; ++it) {
                if (tagsAreRelated(*it, begin2, end2)) return true;
            }
            return false;
        }

        template<class Iterator>
        bool tagsAreRelated(const SizeType tag, const Iterator &begin, const Iterator &end) const {
            for (Iterator it = begin; it != end; ++it) {
                if (tagsAreRelated(tag, *it)) {
                    CUTK_ASSERT(tagsAreRelated(*it, tag));
                    return true;
                }

                CUTK_ASSERT(!tagsAreRelated(*it, tag));
            }

            return false;
        }

        ///@brief override to tell if the serial size changes on the different processes (true) or it is the same (false)
        ///@return true by default
        virtual bool hasStaticSerialSize() const {
            return true;
        }

        virtual void writeLocal(cutk::OutputStream &os) const {
            CUTK_UNUSED(os);
        }

        virtual void readMergeFor(const SizeType remoteRank, cutk::InputStream &is) {
            CUTK_UNUSED(remoteRank);
            CUTK_UNUSED(is);
        }

        virtual bool matchLocalData() const {
            return true;
        }
    };

    class MultigridPredicate : public Predicate {
    public:
        virtual bool tagsAreRelated(const SizeType tag1, const SizeType tag2) const CUTK_OVERRIDE {
            return tag1 + 1 == tag2 || tag1 - 1 == tag2 || tag2 + 1 == tag1;
        }

        //level l is slave of level l-1
        virtual bool areMasterAndSlave(const SizeType tag1, const SizeType tag2) const CUTK_OVERRIDE {
            return tag1 == tag2 + 1;
        }
    };

    class SkipSamePredicate : public Predicate {
    public:
        virtual bool tagsAreRelated(const SizeType tag1, const SizeType tag2) const CUTK_OVERRIDE {
            return tag1 != tag2;
        }

        virtual bool areMasterAndSlave(const SizeType tag1, const SizeType tag2) const CUTK_OVERRIDE {
            return tag1 < tag2;
        }
    };


    class IPairPredicate : public Predicate {
    public:
        virtual void add(const SizeType tag1, const SizeType tag2) = 0;

        virtual ~IPairPredicate() { }
    };

    class SkipPairs : public IPairPredicate {
    public:

        void add(const SizeType tag1, const SizeType tag2) CUTK_OVERRIDE {
            _tags.insert(std::make_pair(tag1, tag2));

            if (tag1 != tag2)
                _tags.insert(std::make_pair(tag2, tag1));
        }

        virtual bool tagsAreRelated(const SizeType tag1, const SizeType tag2) const CUTK_OVERRIDE {
            return _tags.find(std::make_pair(tag1, tag2)) == _tags.end();
        }

        void clear() {
            _tags.clear();
        }

    private:
        std::set<std::pair<SizeType, SizeType> > _tags;
    };


    class ChoosePairs : public IPairPredicate {
    public:

        void add(const SizeType tag1, const SizeType tag2) CUTK_OVERRIDE {
            _tags.insert(std::make_pair(tag1, tag2));

            if (tag1 != tag2)
                _tags.insert(std::make_pair(tag2, tag1));
        }

        virtual bool tagsAreRelated(const SizeType tag1, const SizeType tag2) const CUTK_OVERRIDE {
            return _tags.find(std::make_pair(tag1, tag2)) != _tags.end();
        }

        void clear() {
            _tags.clear();
        }

        virtual ~ChoosePairs() { }

    private:
        std::set<std::pair<SizeType, SizeType> > _tags;
    };

    class MasterAndSlave : public IPairPredicate {
    public:

        void add(const SizeType tag1, const SizeType tag2) CUTK_OVERRIDE {
            _tags.insert(std::make_pair(tag1, tag2));
            _toselect.insert(tag1);
            _toselect.insert(tag2);
        }

        virtual bool tagsAreRelated(const SizeType tag1, const SizeType tag2) const CUTK_OVERRIDE {
            return _tags.find(std::make_pair(tag1, tag2)) != _tags.end() ||
                   _tags.find(std::make_pair(tag2, tag1)) != _tags.end();
        }

        virtual bool areMasterAndSlave(const SizeType tag1, const SizeType tag2) const CUTK_OVERRIDE {
            return _tags.find(std::make_pair(tag1, tag2)) != _tags.end();
        }

        void clear() {
            _tags.clear();
            _toselect.clear();
        }

        virtual bool select(const SizeType tag) const CUTK_OVERRIDE {
            return _toselect.find(tag) != _toselect.end();
        }

    private:
        std::set<std::pair<SizeType, SizeType> > _tags;
        std::set<SizeType> _toselect;
    };

}


#endif //CUTLIBPP_PREDICATE_H

