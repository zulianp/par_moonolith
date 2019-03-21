#ifndef MOONOLITH_LINE_HPP
#define MOONOLITH_LINE_HPP

#include "moonolith_vector.hpp"

namespace moonolith {

	template<typename T, int Dim>
	class Line {
	public:
		using Point = moonolith::Vector<T, Dim>;

		inline T length() const 
		{
			return length(p1 - p0);
		}

		Point p0;
		Point p1;
	};

	template<typename T, int Dim>
	T measure(const Line<T, Dim> &line)
	{
		return length(line.p1 - line.p0);
	}

}

#endif //MOONOLITH_LINE_HPP
