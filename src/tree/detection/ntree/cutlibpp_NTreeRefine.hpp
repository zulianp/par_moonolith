#ifndef CUTLIBPP_N_TREE_REFINE_H
#define CUTLIBPP_N_TREE_REFINE_H 

#include "cutk_SharedPtr.hpp"
#include "ExpressMath.hpp"
#include "cutlibpp_Refine.hpp"
#include "cutlibpp_NTreeBoundPartition.hpp"


namespace cutlibpp {


	template<class Tree>
	class NTreeRefine : public Refine<Tree> {
	public:
	enum { Dimension = Tree::Traits::Dimension };

	typedef typename Tree::Traits Traits;
	typedef typename Traits::DataType DataType;
	typedef cutlibpp::Node<Traits> Node;
	typedef cutlibpp::Branch<Traits> Branch;
	typedef cutlibpp::Leaf<Traits> Leaf;
	typedef cutlibpp::Root<Traits> Root;
	typedef cutlibpp::TreeMemory<Traits> TreeMemory;
	typedef std::make_unsigned<SizeType>::type UnsignedSizeType;



	static const SizeType K = express::StaticPow<2, Dimension>::Result;
	static const SizeType ID_SHIFT = express::StaticUpperBound<K, 10>::Result;

	inline static SizeType GetIdShift()
	{
		return ID_SHIFT;
	}

		/**
		 * @brief use memory.newLeafFor(branch) to allocate the new leaf and call @a makeLeaf yourself on the newly created leaf.
		 */
		 virtual bool makeBranch(Branch &branch, TreeMemory &memory) const
		 {
		 	typedef NTreeBoundPartition<typename Traits::Bound, Dimension> BoundPartitioner;
		 	typedef typename BoundPartitioner::IntVector IntVector;

		 	CUTK_ASSERT(!branch.getBound().isEmpty()); 
		 	if(branch.getBound().isEmpty()) {
		 		return false;
		 	}

		 	const SizeType n = express::Math<SizeType>::Pow(2, Dimension);
		 	branch.setNumberOfChildren(n);
		 	for (SizeType i = 0; i < n; i++) {
		 		cutk::shared_ptr<Leaf> leaf = memory.newLeafFor(branch);

		 		leaf->setBound(BoundPartitioner::NewSubCell(branch.getBound(), i));
		 		branch.setChildAt(i, *leaf);
		 		// this->makeLeaf(*leaf, memory);
		 		cutk::shared_ptr<Branch> parent = cutk::static_pointer_cast<Branch>( memory.getNode( leaf->getParent() ) );
		 		leaf->setGlobalHandle(encode(parent->getGlobalHandle(), i));
		 	}

		 	return true;
		 }

		 inline SizeType encode(const SizeType parentCode, const SizeType childNumber) const
		 {
		 	return MortonEncoder<SizeType, Dimension>::EncodeChild(parentCode, childNumber);
		 }

		/**
		 * @brief yourself on the newly created leaf in @a makeBranch
		 * this method requires you to set the globalHandle which has to be uniquely identifiable in all procs. If the node has aliases
		 * all aliases have to have the same global id in the handle
		 */
		 virtual bool makeLeaf(Leaf &leaf, TreeMemory &memory) const
		 {
		 	// cutk::shared_ptr<Branch> parent = cutk::static_pointer_cast<Branch>( memory.getNode( leaf.getParent() ) );
		 	// leaf.setGlobalHandle( parent->getGlobalHandle().id() * 
		 	// 	GetIdShift() + 
		 	// 	(leaf.getPositionInParent() + 1)  
		 	// 	);
		 	CUTK_ASSERT(false);
		 	return true;
		 }

		};
	}


#endif //CUTLIBPP_N_TREE_REFINE_H
