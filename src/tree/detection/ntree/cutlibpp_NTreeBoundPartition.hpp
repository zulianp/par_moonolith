#ifndef CUTLIBPP_NTREE_BOUND_PARTITION_H
#define CUTLIBPP_NTREE_BOUND_PARTITION_H 

#include "ExpressMath.hpp"
#include "Matrix.hpp"
#include "cutlibpp_Base.hpp"
#include "cutlibpp_MortonEncoder.hpp"


namespace cutlibpp {

	template<class Bound, SizeType Dimension>
	class NTreeBoundPartition {
	public:
		typedef express::Matrix<SizeType, Dimension, 1> IntVector;

		static Bound NewSubCell(const Bound &bound, const int subcellNumber) 
		{
			return NewSubCellAux(bound, subcellNumber, bound.getMinAt(0));
		}

		inline static IntVector HyperCubeIndex(const int i)
		{
			using namespace express;
			IntVector index;
			// if(Dimension == 1) {
			// 	index[0] = i;
			// 	return index;
			// }


			// for(int d = 0; d < Dimension; ++d) {
			// 	const int temp = express::Math<int>::Pow(2, Dimension - (d+1));
			// 	index[d] = (i & temp) == temp;
			// }

			// CUTK_ASSERT (index[0] <= 1 && index[0] >= 0);
			// CUTK_ASSERT (index[1] <= 1 && index[1] >= 0);

			MortonEncoder<SizeType, Dimension>::Decode(i, index.rawPtr());
			CUTK_ASSERT( (MortonEncoder<SizeType, Dimension>::Encode(index.rawPtr()) == i) );
			return index;
		}

	private:

		template<typename Scalar>
		static Bound NewSubCellAux(const Bound &bound, const int subcellNumber, const Scalar &) 
		{
			CUTK_ASSERT (subcellNumber < (express::StaticPow<2, Dimension>::Result));

			Bound ret;
			const IntVector subcellIndex = HyperCubeIndex(subcellNumber);

			for(int d = 0; d < Dimension; d++) {
				CUTK_ASSERT ( bound.getMinAt(d) <= bound.getMaxAt(d) );
				const Scalar parSmallestD = bound.getMinAt(d);
				const Scalar parLargestD = bound.getMaxAt(d);
				const Scalar sizeD = (parLargestD - parSmallestD)/2.0;
				ret.setMinAt(d,  parSmallestD + ((Scalar) subcellIndex[d]) * sizeD);
				ret.setMaxAt(d, parSmallestD + ((Scalar)subcellIndex[d] + 1) * sizeD);
			}

			return ret;
		}
	};
}

#endif //CUTLIBPP_NTREE_BOUND_PARTITION_H
