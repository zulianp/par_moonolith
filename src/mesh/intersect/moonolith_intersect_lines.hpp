#ifndef MOONOLITH_INTERSECT_LINES_HPP
#define MOONOLITH_INTERSECT_LINES_HPP

#include "moonolith_line.hpp"


namespace moonolith {

	template<typename T, int Dim>
	class IntersectLines {
	public:
		using Line = moonolith::Line<T, Dim>;
		using Point = typename Line::Point;
		using Vector = typename Line::Point;

		bool apply(const Line &line1, const Line &line2, Line &result);

	private:
		Vector u, v, w;

	};
}

#endif //MOONOLITH_INTERSECT_LINES_HPP
