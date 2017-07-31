#ifndef CUTLIBPP_BOUND_SYNCHRONIZE_H
#define CUTLIBPP_BOUND_SYNCHRONIZE_H

#include "cutk_Describable.hpp"
#include "cutlibpp_Tree.hpp"

namespace cutlibpp {
	template <class Traits>
	class BoundSynchronize : public cutk::Describable {
	public:
		typedef typename Traits::Bound Bound;

		virtual bool hasStaticSerialSize() const = 0;
		virtual bool intersecting(const SizeType rank) const = 0;

		/////////////////////////////////////////////////////////////////////////////////////
		virtual bool readMergeFor(const SizeType rank, cutk::InputStream &is) = 0;
		virtual bool writeLocal(cutk::OutputStream &os) const = 0;
		
		/////////////////////////////////////////////////////////////////////////////////////

		virtual const Bound &getGlobalBound() const = 0;
	
		virtual void initialize(const Node<Traits> &root, const SizeType nProcs) = 0;


		virtual void describe(std::ostream &os) const
		{
			CUTK_UNUSED(os);
		}
		
		virtual ~BoundSynchronize() {}

	};
}



#endif //CUTLIBPP_BOUND_SYNCHRONIZE_H


