#ifndef MOONOLITH_CONTACT_HPP
#define MOONOLITH_CONTACT_HPP

#include "moonolith_map_quadrature.hpp"
#include "moonolith_project_polygons.hpp"
#include "moonolith_project_convex_polygons.hpp"
#include "moonolith_transform.hpp"
#include "moonolith_shape.hpp"

#include <memory>

namespace moonolith {

    template<typename T, int Dim>
    class AffineContact {};

    template<typename T>
    class AffineContact<T, 2> {
    public:
        using Point = moonolith::Vector<T, 2>;

        Line<T, 2> master, slave;
        Quadrature<T, 2> q_master, q_slave;
        Quadrature<T, 1> q_rule;
    };

    template<typename T>
    class AffineContact<T, 3> {
    public:
        using Point = moonolith::Vector<T, 3>;

        Polygon<T, 3> master, slave;
        Quadrature<T, 3> q_master_physical, q_slave_physical;
        Quadrature<T, 2> q_master, q_slave;
        Quadrature<T, 2> q_rule;

        ProjectConvexPolygons<T> project;

        ///@brief first initialize master, slave, and q_rule, objects
        bool compute()
        {
            return project.project_intersect_and_map_quadrature(
                master,
                slave,
                //ref-quad-rule
                q_rule,
                q_master_physical,
                q_slave_physical
            );
        }
    };

    template<typename T, int Dim>
    class WarpedContact {};

    template<typename T>
    class WarpedContact<T, 2> {
    public:
        using Point = moonolith::Vector<T, 2>;

        ///poly-line
        Storage<Point> master, slave;
        Quadrature<T, 2> q_plane, q_master, q_slave;
        Quadrature<T, 1> q_rule;

        std::shared_ptr<Shape<T, 2, 1>> shape_master, shape_slave;
    };

    template<typename T>
    class WarpedContact<T, 3> {
    public:
        using Point  = moonolith::Vector<T, 3>;
        using Vector = moonolith::Vector<T, 3>;

        Polygon<T, 3> master, slave;
        Quadrature<T, 3> q_plane;
        Quadrature<T, 2> q_rule, q_master, q_slave;
        Plane<T, 3> plane;

        std::shared_ptr<Shape<T, 3, 2>> shape_master, shape_slave;

        ProjectPolygons<T> project;
        Storage<T> gap;

        void make_plane(const Polygon<T, 3> &poly, Plane<T, 3> &plane)
        {
            plane.n.x = 0.0;
            plane.n.y = 0.0;
            plane.n.z = 0.0;
            
            std::size_t n_tris = poly.size() - 2;

            for(std::size_t i = 0; i < n_tris; ++i) {
                const auto &p1 = poly[i];
                const auto &p2 = poly[i+1];
                const auto &p3 = poly[i+2];

                u = p2 - p1;
                u = p3 - p1;

                n  = cross(p2 - p1, p3 - p1);
                // n /= length(n); //use area of the parallelgram has scaling

                plane.n += n;
            }

            auto len_n = length(plane.n); assert(len_n > 0.);

            plane.n /= len_n;
            plane.p = poly.barycenter();
        }

        ///@brief first initialize master, slave, andq_rule, objects
        bool compute()
        {
            //init plane
            make_plane(slave, plane);

            //onto general plane
            if(!project.project_intersect_and_map_quadrature(
                master,
                slave,
                plane,
                q_rule,
                q_plane
            )) {
                return false;
            }

            const std::size_t n_qp = q_rule.n_points();
            q_master.resize(n_qp);
            q_slave.resize(n_qp);
            gap.resize(n_qp);

            ray.dir = plane.n;

            bool ok_master = false, ok_slave = false;
            for(std::size_t k = 0; k < n_qp; ++k) {
                T t_master = 0., t_slave = 0.;
                auto w =  q_rule.weights[k];;

                ok_master = shape_master->intersect(ray, t_master, q_master.points[k]); assert(ok_master);
                ok_slave  = shape_slave->intersect(ray,  t_slave,  q_slave.points[k]);  assert(ok_slave);

                gap[k] = std::abs(t_master) + std::abs(t_slave);

                if(!ok_master || !ok_slave) {
                    //fallback
                    w = 0.;
                }

                q_master.weights[k] = w * project.intersection_ratio_1;
                q_slave.weights[k]  = w * project.intersection_ratio_2;
            }

            return true;
        }

    private:
        //buffers
        Vector u, v, n;
        Ray<T, 3> ray;
    };

    template<typename T, int Dim>
    class ContactAlgorithm {
    public:
        AffineContact<T, Dim> data_affine;
        WarpedContact<T, Dim> data_warped;
        Vector<T, Dim> normal_master, normal_slave;
    };

}

#endif //MOONOLITH_CONTACT_HPP
