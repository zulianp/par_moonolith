#ifndef MOONOLITH_MESH_HPP
#define MOONOLITH_MESH_HPP

#include "par_moonolith_config.hpp"
#include "moonolith_serializable.hpp"
#include "moonolith_expanding_array.hpp"
#include <vector>

namespace moonolith {
	class Elem : public Serializable {
	public:
		virtual ~Elem() {}
	};

	template<class Elem>
	class Traits {
	public:
		static const int Backend = -1;

	};

	template<class Elem_, int Backend = Traits<Elem_>::Backend>
	class Mesh : public Serializable {
	public:
		// virtual ~Mesh() {}
		// virtual void write(OutputStream &stream) const;
		// virtual void read(InputStream &stream);

		// virtual void write(
		// 	const std::vector<Integer>::const_iterator &begin,
		//     const std::vector<Integer>::const_iterator &end,
		//     OutputStream &stream) = 0;


	};
}

#endif //MOONOLITH_MESH_HPP
