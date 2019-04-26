#ifndef MOONOLITH_TRANSFORM_HPP
#define MOONOLITH_TRANSFORM_HPP

#include "moonolith_expanding_array.hpp"
#include "moonolith_vector.hpp"

#include <array>

namespace moonolith {
	
	template<typename T, int Dim, int CoDim = Dim>
	class Transform {
	public:
		using Vector   = moonolith::Vector<T, Dim>;
		using CoVector = moonolith::Vector<T, CoDim>;

		using CoPoint  = moonolith::Vector<T, CoDim>;
		using Point    = moonolith::Vector<T, Dim>;

		virtual ~Transform() {}

		virtual bool apply(const Point &in, CoPoint &out) = 0;
		virtual bool apply_inverse(const CoPoint &in, Point &out) = 0;
	};

	template<typename T, int CoDim>
	class Transform<T, 1, CoDim> {
	public:
		using Vector   = moonolith::Vector<T, 1>;
		using CoVector = moonolith::Vector<T, CoDim>;

		using CoPoint = moonolith::Vector<T, CoDim>;
		using Point   = moonolith::Vector<T, 1>;

		virtual ~Transform() {}

		virtual bool apply(const Point &in, CoPoint &out) = 0;
		virtual bool apply_inverse(const CoPoint &in, Point &out) = 0;

		virtual bool apply(const T &in, CoPoint &out)
		{
			Point in_p = {in};
			return apply(in_p, out);
		}

		virtual bool apply_inverse(const CoPoint &in, T &out)
		{
			Point out_p;
			bool ok = apply_inverse(in, out_p);
			out = out_p.x;
			return ok;
		}
	};


}

#endif //MOONOLITH_TRANSFORM_HPP
