#ifndef MOONOLITH_PLANE_HPP
#define MOONOLITH_PLANE_HPP

#include "opencl_adapter.hpp"
#include "moonolith_line.hpp"

namespace moonolith {
	
	template<typename T, int Dim>
	class Plane {
	public:
		using Point  = moonolith::Vector<T, Dim>;
		using Vector = moonolith::Vector<T, Dim>;

		inline T signed_dist(const Point &q) const
		{
			return dot(n, q - p);
		}

		Vector n;
		Point p;
	};

	template<typename T, int Dim>
	class IntersectLineWithPlane {
	public:
		using Plane = moonolith::Plane<T, Dim>;
		using Line  = moonolith::Line<T, Dim>;
		using Vector = typename Plane::Vector;

		static const short INSIDE   = 1;
		static const short OUTSIDE  = -1;
		static const short COPLANAR = 0;

		short apply(const Line &line, const Plane &plane, T &t, const T tol = 1e-10)
		{
			ray_dir = line.p1 - line.p0;
			auto len = length(ray_dir);
			ray_dir /= len;

			const T cos_angle = dot(plane.n, ray_dir);

			if(fabs(cos_angle) < tol) {
				t = 0;
				return COPLANAR;
			}

			//distance from plane
			const T dist = plane.signed_dist(line.p0);

			//point in ray trajectory
			t = dist/cos_angle;
			t /= len;

			if(dist <= 0. && cos_angle > 0.) {
				//intersection with ray coming from behind the plane
				t *= -1.;
			} else if(dist > 0. && cos_angle < 0.) {
				//intersection with ray coming from the front of the plane
				t *= -1;
			}

			if(t >= -tol && t <= 1. + tol) {
				//inside segment
				return INSIDE;
			} else {
				//outside segment
				return OUTSIDE;
			}
		}

	private:
		Vector ray_dir;
	};

}

#endif //MOONOLITH_PLANE_HPP
