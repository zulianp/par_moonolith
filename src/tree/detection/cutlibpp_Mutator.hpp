#ifndef CUTLIBPP_MUTATOR_H
#define CUTLIBPP_MUTATOR_H 

#include "cutlibpp_Base.hpp"
#include "cutlibpp_ForwardDeclarations.hpp"
#include "cutlibpp_Visitor.hpp"

namespace cutlibpp {
	template<class Traits>
	class Mutator : public Visitor<Traits>, public cutk::Serializable {
	public:
		virtual ~Mutator() {}
		virtual bool success() const = 0;

		virtual void read(cutk::InputStream &is)
		{
			CUTK_UNUSED(is);
			//implement me
			CUTK_ASSERT(false);
		}

		virtual void write(cutk::OutputStream &os) const
		{
			CUTK_UNUSED(os);
			//implement me
			CUTK_ASSERT(false);
		}

		virtual void clear()
		{}


		virtual std::string getName() const
		{
			return "Mutator";
		}
	};
	
}



#endif //CUTLIBPP_MUTATOR_H