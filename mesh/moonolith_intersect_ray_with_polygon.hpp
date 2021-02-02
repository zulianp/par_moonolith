#ifndef MOONOLITH_INTERSECT_RAY_WITH_POLYGON_HPP
#define MOONOLITH_INTERSECT_RAY_WITH_POLYGON_HPP

#include "moonolith_plane.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_ray.hpp"

namespace moonolith {

    template <typename Real>
    class IntersectRayWithPolygon {
    public:
        enum Culling { BACK_FACE_CULLING = 0, FRONT_FACE_CULLING = 1, NONE = 2 };

        using Point = moonolith::Vector<Real, 3>;

        bool apply(const Ray<Real, 3> &ray, const Polygon<Real, 3> &poly, Real &t, Point &p) {
            u = poly[1] - poly[0];
            v = poly[2] - poly[0];

            u /= length(u);
            v /= length(v);

            plane.p = poly[0];
            plane.n = cross(u, v);
            plane.n /= length(plane.n);

            if (BACK_FACE_CULLING == culling_) {
                if (dot(plane.n, ray.dir) >= 0.0) return false;
            } else if (FRONT_FACE_CULLING == culling_) {
                if (dot(plane.n, ray.dir) <= 0.0) return false;
            }

            if (!plane.intersect(ray, t)) {
                return t;
            }

            p = ray.o + t * ray.dir;

            return contains(poly, plane.n, p);
        }

        bool contains(const Polygon<Real, 3> &poly, const Point &normal, const Point &p) {
            const Integer n = poly.size();
            for (Integer i = 0; i < n; ++i) {
                Integer ip1 = (i + 1 == n) ? 0 : i + 1;
                u = poly[i] - p;
                v = poly[ip1] - p;

                if (dot(cross(u, v), normal) < -tol_) {
                    return false;
                }
            }

            return true;
        }

        void set_culling(const Culling &opt) { culling_ = opt; }
        void set_tol(const Real tol) { tol_ = tol; }

    private:
        Plane<Real, 3> plane;
        Point u, v;

        Culling culling_{BACK_FACE_CULLING};
        Real tol_{GeometricTol<Real>::value()};
    };
}  // namespace moonolith

#endif  // MOONOLITH_INTERSECT_RAY_WITH_POLYGON_HPP
