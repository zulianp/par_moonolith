#ifndef MOONOLITH_POLYHEDRON_HPP
#define MOONOLITH_POLYHEDRON_HPP

#include "par_moonolith_config.hpp"
#include "opencl_adapter.hpp"

#include <vector>

namespace moonolith {

	template<typename T>
	class PMesh {
	public:
		using Point = moonolith::Vector<T, 3>;

		//types
		const static int UNSTRUCTURED = 0;
		const static int AABB = 1;
		const static int TET = 2;
		const static int HEX = 3;
		const static int SURF = 4;
		const static int TRIANGLE = 5;
		const static int QUAD = 6;

		std::vector<Integer> el_ptr;
		std::vector<Integer> el_index;
		std::vector<Point> points;

		short type;
	};

	template<typename T>
	using Polyhedron = PMesh<T>;
}

#endif //MOONOLITH_POLYHEDRON_HPP
