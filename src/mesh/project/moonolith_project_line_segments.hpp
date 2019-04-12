#ifndef MOONOLITH_PROJECT_LINE_SEGMENTS_HPP
#define MOONOLITH_PROJECT_LINE_SEGMENTS_HPP

#include "moonolith_line.hpp"
#include "moonolith_simplex_transform.hpp"
#include "moonolith_map_quadrature.hpp"

namespace moonolith {

    template<typename T>
    class ProjectLineSegments {
    public:
        using Line2 = moonolith::Line<T, 2>;

        bool apply(const Line2 &projected,
                   const Line2 &onto,
                   Line2 &result_projected,
                   Line2 &result_onto)
        {
            using std::max;
            using std::min;

            //////////////////////////////////////////////////////////////////////////////////////////
            //computing geometric surface projection
            //moving from global space to reference space

            make(onto.p0, onto.p1, trafo);
            trafo.apply_inverse(projected.p0, ref_projected.p0);
            trafo.apply_inverse(projected.p1, ref_projected.p1);

            T x_min, y_min;
            T x_max, y_max;

            if(ref_projected.p0.x < ref_projected.p1.x) {
                x_min = ref_projected.p0.x;
                y_min = ref_projected.p1.x;

                x_max = ref_projected.p0.y;
                y_max = ref_projected.p1.y;
            } else {
                x_min = ref_projected.p0.y;
                y_min = ref_projected.p1.y;

                x_max = ref_projected.p0.x;
                y_max = ref_projected.p1.x;
            }

            //check if there is any intersection
            if(x_max <= 0) {
                return false;
            }

            if(x_min >= 1) {
                return false;
            }

            //////////////////////////////////////////////////////////////////////////////////////////

            const T x_min_isect = max(x_min, (T)0);
            const T x_max_isect = min(x_max, (T)1);

            const T dx = (x_max - x_min);
            const T dy = (y_max - y_min);

            const T y_min_isect = (x_min_isect - x_min) / dx * dy + y_min;
            const T y_max_isect = (x_max_isect - x_min) / dx * dy + y_min;

            //store intersection lines
            ref_projected.p0.x = x_min_isect;
            ref_projected.p0.y = y_min_isect;
            ref_projected.p1.x = x_max_isect;
            ref_projected.p1.y = y_max_isect;

            ref_onto.p0.x = x_min_isect;
            ref_onto.p0.y = 0.0;
            ref_onto.p1.x = x_max_isect;
            ref_onto.p1.y = 0.0;

            //////////////////////////////////////////////////////////////////////////////////////////

            //move back to global coordinates
            trafo.apply(ref_projected.p0, result_projected.p0);
            trafo.apply(ref_projected.p1, result_projected.p1);

            //move back to global coordinates
            trafo.apply(ref_onto.p0, result_onto.p0);
            trafo.apply(ref_onto.p1, result_onto.p1);
            return true;
        }

        bool project_intersect_and_map_quadrature(
            const Line2 &projected,
            const Line2 &onto,
            //ref-quad-rule
            const Quadrature1<T>  &q_ref,
            Quadrature2<T>  &projected_q,
            Quadrature2<T>  &onto_q
        )
        {

            if(!apply(projected,
                     onto,
                     result_projected_buff,
                     result_onto_buff))
            {
                return false;
            }

            map(q_ref, measure(result_projected_buff)/measure(projected), result_projected_buff, projected_q);
            map(q_ref, measure(result_onto_buff)/measure(onto),           result_onto_buff,      onto_q);
            return true;
        }

    private:
        AffineTransform<T, 2, 2> trafo;
        Line<T, 2> ref_projected, ref_onto;

        Line2 result_projected_buff, result_onto_buff;

    };

}

#endif //MOONOLITH_PROJECT_LINE_SEGMENTS_HPP
