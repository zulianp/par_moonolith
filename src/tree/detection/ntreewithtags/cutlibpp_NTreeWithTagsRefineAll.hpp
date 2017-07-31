//
// Created by Patrick Zulian on 20/08/15.
//

#ifndef CUTLIBPP_CUTLIBPP_NTREEWITHTAGSREFINEENTIRETREE_HPP
#define CUTLIBPP_CUTLIBPP_NTREEWITHTAGSREFINEENTIRETREE_HPP

#include "cutlibpp_RefineAll.hpp"
#include "cutlibpp_ForwardDeclarations.hpp"
#include "cutlibpp_Predicate.hpp"

namespace cutlibpp {
    template<class Tree>
    class NTreeWithTagsRefineAll : public RefineAll<typename Tree::Traits> {
    public:
        typedef typename Tree::Traits Traits;
        typedef cutlibpp::Node<Traits> Node;
        typedef cutlibpp::Leaf<Traits> Leaf;
        typedef cutlibpp::TreeMemory<Traits> TreeMemory;

        virtual NavigatorOption visit(Node &node, TreeMemory &memory) {
            CUTK_UNUSED(node);
            CUTK_UNUSED(memory);
            return CONTINUE;
        }

        virtual NavigatorOption visit(Leaf &node, TreeMemory &memory) {
            CUTK_UNUSED(node);
            CUTK_UNUSED(memory);

            if(!this->canRefine(node, memory)) return CONTINUE;

            return (!_predicate ||
                     _predicate->tagsAreRelated(node.tags().begin(), node.tags().end(), node.tags().begin(), node.tags().end())
                    ) ? REFINE : CONTINUE;
        }

        virtual bool success() const
        {
            return true;
        }

        NTreeWithTagsRefineAll(const cutk::shared_ptr<Predicate> &predicate)
                : _predicate(predicate)
        {}

    private:
        cutk::shared_ptr<Predicate> _predicate;
    };
}

#endif //CUTLIBPP_CUTLIBPP_NTREEWITHTAGSREFINEENTIRETREE_HPP
