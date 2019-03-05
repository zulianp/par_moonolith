#ifndef MOONOLITH_TRIANGULATE_IMPL_HPP
#define MOONOLITH_TRIANGULATE_IMPL_HPP

#include "moonolith_triangulate.hpp"

/* a quantity small enough to be zero */
#define TRIANGULATE_TOL 1e-10

namespace moonolith {

    namespace private_ {

        template<typename T>
        using Point2 = moonolith::Vector<T, 2>;

        template<typename T>
        using Polygon2 = moonolith::Polygon<T, 2>;

        template<typename T>
        using Triangle2 = Point2<T>[3];
        
        template<typename T>
        T signed_triangle_area(
            const Point2<T> &a,
            const Point2<T> &b,
            const Point2<T> &c)
        {
            return( (a.x*b.y - a.y*b.x + a.y*c.x
               - a.x*c.y + b.x*c.y - c.x*b.y) / 2.0 );
        }
        
        template<typename T>
        T triangle_area(const Point2<T> &a, const Point2<T> &b, const Point2<T> &c)
        {
            using std::abs;
            return( abs(signed_triangle_area(a, b, c)) );
        }
        
        template<typename T>
        bool ccw(const Point2<T> &a, const Point2<T> &b, const Point2<T> &c)
        {
            return (signed_triangle_area(a, b, c) > TRIANGULATE_TOL);
        }
        
        template<typename T>
        bool cw(const Point2<T> &a, const Point2<T> &b, const Point2<T> &c)
        {
            return (signed_triangle_area(a,b,c) < - TRIANGULATE_TOL);
        }
        
        template<typename T>        
        bool point_in_triangle(const Point2<T> &p, const Triangle2<T> &t)
        {
            for (int i = 0; i < 3; i++) {
                if (cw(t[i], t[(i+1)%3], p)) return false;
            }
            
            return true;
        }
        
        template<typename T>
        bool ear_Q(int i, int j, int k, const Polygon2<T> &p)
        {
            if (cw(p.points[i], p.points[j], p.points[k])) return false;

            Triangle2<T> t;     
            t[0] = p.points[i];
            t[1] = p.points[j];
            t[2] = p.points[k];

            const int n_points = p.size();

            for (int m = 0; m < n_points; m++) {
                if ((m!=i) && (m!=j) && (m!=k)) {
                    if (point_in_triangle(p.points[m],t)) return false;
                }
            }
            
            return true;
        }
        
        inline void add_triangle(int i, int j, int k, Storage<int> &t)
        {
            t.push_back(i);
            t.push_back(j);
            t.push_back(k);   
        }
    }

    template<typename T>
    void TriangulatePolygon<T>::apply(const Polygon<T, 2> &p, Storage<int> &t)
    {
        t.clear();

        int n_points = p.size();

        l.resize(n_points);
        r.resize(n_points);

        for (int i = 0; i < n_points; i++) { 
            l[i] = ((i-1) + n_points) % n_points;
            r[i] = ((i+1) + n_points) % n_points;
        }
        
        int i = n_points-1;
        while (t.size() < (n_points-2)) {
            i = r[i];

            if (private_::ear_Q(l[i], i, r[i], p)) {
                private_::add_triangle(l[i], i, r[i], t);
                l[ r[i] ] = l[i];
                r[ l[i] ] = r[i];
            }
        }
    }
}

#undef TRIANGULATE_TOL

#endif //MOONOLITH_TRIANGULATE_IMPL_HPP
