#ifndef MOONOLITH_ELEM_QUAD_HPP
#define MOONOLITH_ELEM_QUAD_HPP

#include "moonolith_elem.hpp"
#include "moonolith_gauss_quadrature_rule.hpp"
#include "moonolith_polygon_impl.hpp"
#include "moonolith_polygonal_element.hpp"

namespace moonolith {

    template<typename T, int Order_, int PhysicalDim_ = 2>
    class Quad : public PolygonalElement<T, PhysicalDim_> {};

    // template<typename T_, int PhysicalDim_>
    // class Quad<T_, 0, PhysicalDim_> final : public Elem<T_, 2, PhysicalDim_> {
    // public:
    //     static const int Order = 1;
    //     static const int Dim   = 2;
    //     static const int PhysicalDim = PhysicalDim_;
    //     static const int NNodes = 1;

    //     using T = T_;

    //     using Vector   = moonolith::Vector<T, Dim>;
    //     using CoVector = moonolith::Vector<T, PhysicalDim>;

    //     using Point   = moonolith::Vector<T, Dim>;
    //     using CoPoint = moonolith::Vector<T, PhysicalDim>;

    // private:

    //     class Fun final {
    //     public:

    //         Fun()
    //         {
    //             f[0] = [](const Point &) -> T {
    //                 return 1.0;
    //             };
    //         }

    //         std::array<std::function<T (const Point &)>, NNodes> f;
    //     };

    //     class Grad final {
    //     public:
    //         Grad()
    //         {
    //             f[0] = [](const Point &, Vector &g) {
    //                g.x = 0.0;
    //                g.y = 0.0;
    //             };
    //         }

    //         std::array<std::function<void (const Point &, Vector &)>, NNodes> f;
    //     };
        

    // public:

    //     T fun(const Integer i, const Point &p) const override
    //     {
    //         return fun_.f[i](p);
    //     }

    //     void grad(const Integer i, const Point &p, Vector &g) const override
    //     {
    //         grad_.f[i](p, g);
    //     }

    //     void hessian(const Integer i, const Point &p, std::array<T, Dim*Dim> &H)
    //     {
    //         //hessian_.f[i](p, H);
    //         assert(false);
    //     }

    //     void jacobian(const Point &p, std::array<T, PhysicalDim*Dim> &J) const override
    //     {
    //         (void)p;
    //         affine_approx_jacobian(J);
    //     }

    //     void affine_approx_jacobian(std::array<T, PhysicalDim*Dim> &J) const override
    //     {
    //        const auto &p0 = points_[0];

    //        for(int i = 0; i < PhysicalDim; ++i) {
    //            const int i_offset = i * Dim;
    //             J[i_offset]     = points_[1][i] - p0[i];
    //             J[i_offset + 1] = points_[3][i] - p0[i];
    //        }
    //     }

    //     CoPoint &node(const Integer i) override
    //     {
    //         return nodes_[i];
    //     }

    //     const CoPoint &node(const Integer i) const override
    //     {
    //         return nodes_[i];
    //     }

    //     void point(const Point &p, CoPoint &q) const override
    //     {
    //         Affine<Quad>::point(points_, {0, 1, 3}, p, q);
    //     }

    //     Quad() : is_affine_(false) {}

    //     bool is_affine() const override { return is_affine_; }
    //     inline int order() const override { return Order; }

    //     void set_affine(const bool val) {
    //         is_affine_ = val;
    //     }

    //     inline void make_reference()
    //     {
    //         Reference<Quad>::points(nodes_);
    //         Reference<Quad<T, 1, PhysicalDim>>::points(points_);
    //         set_affine(true);
    //     }

    //     inline int n_nodes() const override { return NNodes; }

    //     inline const std::array<CoPoint, 4> &points() const { return points_; }

    //     inline CoPoint &point(const Integer idx)
    //     {
    //         return points_[idx];
    //     }

    //     inline const CoPoint &point(const Integer idx) const
    //     {
    //         return points_[idx];
    //     }


    //     inline ElemType type() const override
    //     {
    //         return QUAD1;
    //     }

    //     inline bool is_simplex() const override { return false; }

    //     inline T measure() const override
    //     {
    //         return trapezoid_area(points_[0], points_[1], points_[3]);
    //     }

    //     inline T reference_measure() const override { return 1.0; }

    // private:
    //     std::array<CoPoint, NNodes> nodes_;
    //     std::array<CoPoint, 4> points_;

    //     const Fun  fun_;
    //     const Grad grad_;
    //     bool is_affine_;
    // };

    // template<typename T, int PhysicalDim>
    // class Reference<Quad<T, 0, PhysicalDim>> {
    // public:
    //     static const int NNodes = 1;
        
    //     template<class Point, std::size_t Size>
    //     static void points(std::array<Point, Size> &nodes)
    //     {
    //         static_assert(Size >= NNodes, "size must be at least 4");
    //         //p0
    //         nodes[0].x = 0.5;
    //         nodes[0].y = 0.5;
    //     }

    //     inline static T measure() { return 1.0; }
    // };

    //////////////////////////////////////////////////////////////////////////////////

    // template<typename T_, int PhysicalDim_>
    // class Quad<T_, 1, PhysicalDim_> final : public Elem<T_, 2, PhysicalDim_> {
    // public:
    //     static const int Order = 1;
    //     static const int Dim   = 2;
    //     static const int PhysicalDim = PhysicalDim_;
    //     static const int NNodes = 4;

    //     using T = T_;

    //     using Vector   = moonolith::Vector<T, Dim>;
    //     using CoVector = moonolith::Vector<T, PhysicalDim>;

    //     using Point   = moonolith::Vector<T, Dim>;
    //     using CoPoint = moonolith::Vector<T, PhysicalDim>;

    // private:

    //     class Fun final {
    //     public:

    //         Fun()
    //         {
    //             f[0] = [](const Point &p) -> T {
    //                 return (1.0 - p.x) * (1.0 - p.y);
    //             };

    //             f[1] = [](const Point &p) -> T {
    //                 return  p.x * (1.0 - p.y);
    //             };

    //             f[2] = [](const Point &p) -> T {
    //                 return p.x * p.y;
    //             };

    //             f[3] = [](const Point &p) -> T {
    //                 return (1.0 - p.x) * p.y;
    //             };
    //         }

    //         std::array<std::function<T (const Point &)>, 4> f;
    //     };

    //     class Grad final {
    //     public:
    //         Grad()
    //         {
    //             //f:= (1.0 - p.x) * (1.0 - p.y)
    //             f[0] = [](const Point &p, Vector &g) {
    //                g.x = p.y - 1.0;
    //                g.y = p.x - 1.0;
    //             };

    //             //f:= p.x * (1.0 - p.y)
    //             f[1] = [](const Point &p, Vector &g) {
    //                g.x = 1.0 - p.y;
    //                g.y = -p.x;
    //             };

    //             //f := p.x * p.y
    //             f[2] = [](const Point &p, Vector &g) {
    //                 g.x = p.y;
    //                 g.y = p.x;
    //             };

    //             //f := (1.0 - p.x) * p.y
    //             f[3] = [](const Point &p, Vector &g) {
    //                 g.x = -p.y;
    //                 g.y = 1.0 - p.x;
    //             };
    //         }

    //         std::array<std::function<void (const Point &, Vector &)>, 4> f;
    //     };
        
    //     class Hessian final {
    //     public:
    //         Hessian()
    //         {   
    //             // f:= (1.0 - p.x) * (1.0 - p.y)
    //             // g.x = p.y - 1.0;
    //             // g.y = p.x - 1.0;
    //             f[0] = [](const Point &p, std::array<T, Dim*Dim> &H) {
    //                 H[0] = 0.0;
    //                 H[1] = 1.0;
    //                 H[2] = 1.0;
    //                 H[3] = 0.0;
    //             };

    //             //f:= p.x * (1.0 - p.y)
    //             // g.x = 1.0 - p.y;
    //             // g.y = -p.x;
    //             f[1] = [](const Point &p, std::array<T, Dim*Dim> &H) {
    //                H[0] = 0.0;
    //                H[1] = -1.0;
    //                H[2] = -1.0;
    //                H[3] = 0.0;
    //             };

    //             // g.x = p.y;
    //             // g.y = p.x;
    //             f[2] = [](const Point &p, std::array<T, Dim*Dim> &H) {
    //               H[0] = 0.0;
    //               H[1] = 1.0;
    //               H[2] = 1.0;
    //               H[3] = 0.0;
    //             };

    //             //f := (1.0 - p.x) * p.y
    //             // g.x = -p.y;
    //             // g.y =  1.0 - p.x;
    //             f[3] = [](const Point &p, std::array<T, Dim*Dim> &H) {
    //                H[0] = 0.0;
    //                H[1] = -1.0;
    //                H[2] = -1.0;
    //                H[3] = 0.0;
    //             };
    //         }

    //         std::array<std::function<void (const Point &, std::array<T, Dim*Dim> &)>, 4> f;
    //     };


    // public:

    //     T fun(const Integer i, const Point &p) const override
    //     {
    //         return fun_.f[i](p);
    //     }

    //     void grad(const Integer i, const Point &p, Vector &g) const override
    //     {
    //         grad_.f[i](p, g);
    //     }

    //     void hessian(const Integer i, const Point &p, std::array<T, Dim*Dim> &H)
    //     {
    //         hessian_.f[i](p, H);
    //     }


    //     void jacobian(const Point &p, std::array<T, PhysicalDim*Dim> &J) const override
    //     {
    //         if(is_affine()) {
    //             affine_approx_jacobian(J);
    //             return;
    //         }

    //         IsoParametric<Quad>::jacobian(*this, p, J);
    //     }

    //     void affine_approx_jacobian(std::array<T, PhysicalDim*Dim> &J) const override
    //     {
    //        const auto &p0 = node(0);

    //        for(int i = 0; i < PhysicalDim; ++i) {
    //            const int i_offset = i * Dim;
    //             J[i_offset]     = node(1)[i] - p0[i];
    //             J[i_offset + 1] = node(3)[i] - p0[i];
    //        }
    //     }

    //     CoPoint &node(const Integer i) override
    //     {
    //         return nodes_[i];
    //     }

    //     const CoPoint &node(const Integer i) const override
    //     {
    //         return nodes_[i];
    //     }

    //     void point(const Point &p, CoPoint &q) const override
    //     {
    //         IsoParametric<Quad>::point(*this, p, q);
    //     }

    //     Quad() : is_affine_(false) {}

    //     bool is_affine() const override { return is_affine_; }
    //     inline int order() const override { return Order; }
       
    //     void set_affine(const bool val) {
    //         is_affine_ = val;
    //     }

    //     inline void make_reference()
    //     {
    //         Reference<Quad>::points(nodes_);
    //         set_affine(true);
    //     }

    //     inline int n_nodes() const override { return NNodes; }

    //     inline ElemType type() const override
    //     {
    //         return QUAD4;
    //     }

    //     inline bool is_simplex() const override { return false; }

    //     inline T measure() const override
    //     {
    //         if(is_affine()) {
    //             return trapezoid_area(nodes_[0], nodes_[1], nodes_[3]);
    //         } else {
    //             Quadrature<T, Dim> q;
    //             Gauss::Quad::get(1, q);
    //             return IsoParametric<Quad>::measure(*this, q);
    //         }
    //     }

    //     inline T approx_measure() const override
    //     {
    //         return trapezoid_area(nodes_[0], nodes_[1], nodes_[3]);
    //     }

    //     inline T reference_measure() const override { return 1.0; }

    // private:
    //     std::array<CoPoint, 4> nodes_;
    //     const Fun  fun_;
    //     const Grad grad_;
    //     const Hessian hessian_;
    //     bool is_affine_;
    // };


    // template<typename T, int PhysicalDim>
    // class Reference<Quad<T, 1, PhysicalDim>> {
    // public:
    //     // using Point = typename Quad<T, 1, PhysicalDim>::Point;
    //     static const int NNodes = 4;
        
    //     template<class Point, std::size_t Size>
    //     static void points(std::array<Point, Size> &nodes)
    //     {
    //         static_assert(Size >= 4, "size must be at least 4");
    //         //p0
    //         nodes[0].x = 0.0;
    //         nodes[0].y = 0.0;

    //         //p1
    //         nodes[1].x = 1.0;
    //         nodes[1].y = 0.0;

    //         //p2
    //         nodes[2].x = 1.0;
    //         nodes[2].y = 1.0;

    //         //p3
    //         nodes[3].x = 0.0;
    //         nodes[3].y = 1.0;
    //     }

    //     inline static T measure() { return 1.0; }
    // };


    // template<typename T_, int PhysicalDim_>
    // class Quad<T_, 2, PhysicalDim_> final : public Elem<T_, 2, PhysicalDim_> {
    // public:
    //     static const int Order = 2;
    //     static const int Dim   = 2;
    //     static const int PhysicalDim = PhysicalDim_;
    //     static const int NNodes = 8;

    //     using T = T_;

    //     using Vector   = moonolith::Vector<T, Dim>;
    //     using CoVector = moonolith::Vector<T, PhysicalDim>;

    //     using Point   = moonolith::Vector<T, Dim>;
    //     using CoPoint = moonolith::Vector<T, PhysicalDim>;

    // private:

    //     class Fun final {
    //     public:

    //         Fun()
    //         {
    //             //corners
    //             f[0] = [](const Point &p) -> T {
    //                 return 2.0 * (1.0 - p.x) * (p.y - 1.0) * (p.x + p.y - 0.5);
    //             };

    //             f[1] = [](const Point &p) -> T {
    //                 return 2.0 * p.x * (p.y - 1.0) * (p.y - p.x + 0.5);
    //             };

    //             f[2] = [](const Point &p) -> T {
    //                 return 2.0 * p.x * p.y * (p.x + p.y - 3.0/2.0);
    //             };

    //             f[3] = [](const Point &p) -> T {
    //                 return 2.0 * p.y * (p.x - 1.0) * (p.x - p.y + 0.5);
    //             };

    //             //edges
    //             f[4] = [](const Point &p) -> T {
    //                 return 4.0 * (1.0 - p.y) * (p.x - p.x*p.x);
    //             };

    //             f[5] = [](const Point &p) -> T {
    //                 return 4.0 * p.x * (p.y - p.y*p.y);
    //             };

    //             f[6] = [](const Point &p) -> T {
    //                 return 4.0 * p.y * (p.x - p.x*p.x);
    //             };

    //             f[7] = [](const Point &p) -> T {
    //                 return 4.0 * (1.0 - p.x) * (p.y - p.y*p.y);
    //             };

    //         }

    //         std::array<std::function<T (const Point &)>, 8> f;
    //     };

    //     class Grad final {
    //     public:
    //         Grad()
    //         {
    //             //corners

    //             //f:= 2.0 * (1.0 - x) * (y - 1.0) * (x + y - 0.5);
    //             f[0] = [](const Point &p, Vector &g) {
    //                 g.x = -3.0 + p.x * (4.0 - 4.0 * p.y) + 5 * p.y - 2.0 * p.y * p.y;
    //                 g.y = -3.0 - 2.0 * p.x * p.x + p.x * (5.0 - 4.0 * p.y) + 4.0 * p.y;
    //             };

    //             //f := 2.0 * x * (y - 1.0) * (y - x + 0.5);
    //             f[1] = [](const Point &p, Vector &g) {
    //                 g.x = -1.0 + p.x * (4.0 - 4.0 * p.y) - p.y + 2 * p.y*p.y;
    //                 g.y = p.x * (-1.0 - 2.0 * p.x + 4.0 * p.y);
    //             };

    //             //f := 2.0 * x * y * (x + y - 3.0/2.0);
    //             f[2] = [](const Point &p, Vector &g) {
    //                 g.x = 2.0 * p.x * p.y + 2.0 * p.y * (-1.5 + p.x + p.y);
    //                 g.y = 2.0 * p.x * (-1.5 + p.x + 2.0 * p.y);
    //             };

    //             //f:= 2.0 * y * (x - 1.0) * (x - y + 0.5);
    //             f[3] = [](const Point &p, Vector &g) {
    //                 g.x = (-1.0 + 4.0 * p.x - 2.0 * p.y) * p.y;
    //                 g.y = -1.0 + 2.0 * p.x * p.x + p.x * (-1.0 - 4.0 * p.y) + 4.0 * p.y;
    //             };

    //             //edges

    //             //f:= 4.0 * (1.0 - y) * (x - x*x)
    //             f[4] = [](const Point &p, Vector &g) {
    //                 g.x = 8.0 * (-0.5 + p.x) * (-1. + p.y);
    //                 g.y = 4.0 * (-1.0 + p.x) * p.x;
    //             };

    //             //f:= 4.0 * x * (y - y*y)
    //             f[5] = [](const Point &p, Vector &g) {
    //                 g.x = 4.0 * (p.y - p.y*p.y);
    //                 g.y = 4.0 * p.x *(1.0 - 2.0 * p.y);
    //             };

    //             //f:= 4.0 * y * (x - x*x);
    //             f[6] = [](const Point &p, Vector &g) {
    //                 g.x = 4.0 * p.y * (1.0 - 2.0 * p.x);
    //                 g.y = 4.0 * (p.x - p.x*p.x);
    //             };

    //             //f:= 4.0 * (1.0 - x) * (y - y*y)
    //             f[7] = [](const Point &p, Vector &g) {
    //                 g.x = 4.0 * (-1.0 + p.y) * p.y;
    //                 g.y = 8.0 * (-1.0 + p.x) * (-0.5 + p.y);
    //             };
    //         }

    //         std::array<std::function<void (const Point &, Vector &)>, 8> f;
    //     };

    //     class Hessian final {
    //     public:
    //         Hessian()
    //         {
    //             //corners
    //             //g.x = -3.0 + p.x * (4.0 - 4.0 * p.y) + 5.0 * p.y - 2.0 * p.y * p.y;
    //             //g.y = -3.0 + p.x * (5.0 - 4.0 * p.y) + 4.0 * p.y - 2.0 * p.x * p.x;
    //             f[0] = [](const Point &p, std::array<T, Dim*Dim> &H) {
    //                 const auto xy = -4.0 * p.x + 5.0 - 4.0 * p.y;

    //                 H[0] = (4.0 - 4.0 * p.y);
    //                 H[1] = xy;
    //                 H[2] = xy;
    //                 H[3] = p.x + 4.0;
    //             };

    //             //g.x = -1.0 + p.x * (4.0 - 4.0 * p.y) - p.y + 2 * p.y*p.y;
    //             //g.y = p.x * (-1.0 - 2.0 * p.x + 4.0 * p.y);
    //             f[1] = [](const Point &p, std::array<T, Dim*Dim> &H) {
    //                 const auto xy = 4.0 * (p.y - p.x) - 1;

    //                 H[0] = (4.0 - 4.0 * p.y);
    //                 H[1] = xy;
    //                 H[2] = xy;
    //                 H[3] = p.x + 4.0;
    //             };

    //             //g.x = 2.0 * x * y + 2.0 * y * (-1.5 + x + y);
    //             //g.y = 2.0 * x * (-1.5 + x + 2.0 * y);
    //             f[2] = [](const Point &p, std::array<T, Dim*Dim> &H) {
    //                 const auto xy = 4.0 * (p.x + p.y) - 3;

    //                 H[0] = 4.0 * p.y;
    //                 H[1] = xy;
    //                 H[2] = xy;
    //                 H[3] = 4.0 * p.x;
    //             };

    //             //g.x = (-1.0 + 4.0 * x - 2.0 * y) * y;
    //             //g.y = -1.0 + 2.0 * x * x + x * (-1.0 - 4.0 * y) + 4.0 * y;
    //             f[3] = [](const Point &p, std::array<T, Dim*Dim> &H) {
    //                 const auto xy = 4.0 * (p.x - p.y) - 1;

    //                 H[0] = 4.0 * p.y;
    //                 H[1] = xy;
    //                 H[2] = xy;
    //                 H[3] = 4.0 - 4.0 * p.x;
    //             };

    //             //edges
    //             //g.x = 8.0 * (-0.5 + x) * (-1. + y);
    //             //g.y = 4.0 * (-1.0 + x) * x;
    //             f[4] = [](const Point &p, std::array<T, Dim*Dim> &H) {
    //                 const auto xy = 8.0 * p.x - 4.0;

    //                 H[0] = 8.0 * p.y - 8.0;
    //                 H[1] = xy;
    //                 H[2] = xy;
    //                 H[3] = 0.0;
    //             };

    //             //g.x = 4.0 * (y - y*y);
    //             //g.y = 4.0 * x * (1.0 - 2.0 * y);
    //             f[5] = [](const Point &p, std::array<T, Dim*Dim> &H) {
    //                 const auto xy = 4.0 - 8*p.y;

    //                 H[0] = 0.0;
    //                 H[1] = xy;
    //                 H[2] = xy;
    //                 H[3] = -4.0 * p.x;
    //             };

    //             //g.x = 4.0 * y * (1.0 - 2.0 * x);
    //             //g.y = 4.0 * (x - x*x);
    //             f[6] = [](const Point &p, std::array<T, Dim*Dim> &H) {
    //                 const auto xy = 4.0 - 8*p.x;

    //                 H[0] = -4.0 * p.y;
    //                 H[1] = xy;
    //                 H[2] = xy;
    //                 H[3] = 0.0;
    //             };

    //             //g.x = 4.0 * (-1.0 + p.y) * p.y;
    //             //g.y = 8.0 * (-1.0 + p.x) * (-0.5 + p.y);
    //             f[7] = [](const Point &p, std::array<T, Dim*Dim> &H) {
    //                 const auto xy = 8.0 * p.y - 4.0;

    //                 H[0] = 0.0;
    //                 H[1] = xy;
    //                 H[2] = xy;
    //                 H[3] = 8.0 * p.x - 8.0;
    //             };
    //         }

    //         std::array<std::function<void (const Point &, std::array<T, Dim*Dim> &)>, 8> f;
    //     };

    // public:

    //     T fun(const Integer i, const Point &p) const override
    //     {
    //         return fun_.f[i](p);
    //     }

    //     void grad(const Integer i, const Point &p, Vector &g) const override
    //     {
    //         grad_.f[i](p, g);
    //     }

    //     void hessian(const Integer i, const Point &p, std::array<T, Dim*Dim> &H)
    //     {
    //         hessian_.f[i](p, H);
    //     }

    //     void jacobian(const Point &p, std::array<T, PhysicalDim*Dim> &J) const override
    //     {
    //         if(is_affine()) {
    //             affine_approx_jacobian(J);
    //             return;
    //         }

    //         IsoParametric<Quad>::jacobian(*this, p, J);
    //     }

    //     void affine_approx_jacobian(std::array<T, PhysicalDim*Dim> &J) const override
    //     {
    //        const auto &p0 = node(0);

    //        for(int i = 0; i < PhysicalDim; ++i) {
    //            const int i_offset = i * Dim;
    //             J[i_offset]     = node(1)[i] - p0[i];
    //             J[i_offset + 1] = node(3)[i] - p0[i];
    //        }
    //     }

    //     CoPoint &node(const Integer i) override
    //     {
    //         return nodes_[i];
    //     }

    //     const CoPoint &node(const Integer i) const override
    //     {
    //         return nodes_[i];
    //     }

    //     void point(const Point &p, CoPoint &q) const override
    //     {
    //         IsoParametric<Quad>::point(*this, p, q);
    //     }

    //     Quad() : is_affine_(false) {}

    //     bool is_affine() const override { return is_affine_; }
    //     inline int order() const override { return Order; }

    //     inline void set_affine(const bool val)
    //     {
    //         is_affine_ = val;
    //     }

    //     inline int n_nodes() const override { return NNodes; }

    //     inline void make_reference()
    //     {
    //         Reference<Quad>::points(nodes_);
    //         set_affine(true);
    //     }

    //     inline ElemType type() const override
    //     {
    //         return QUAD8;
    //     }

    //     inline bool is_simplex() const override { return false; }


    //     inline T measure() const override
    //     {
    //         if(is_affine()) {
    //             return trapezoid_area(nodes_[0], nodes_[1], nodes_[3]);
    //         } else {
    //             Quadrature<T, Dim> q;
    //             Gauss::Quad::get(2, q);
    //             return IsoParametric<Quad>::measure(*this, q);
    //         }
    //     }

    //     inline T approx_measure() const override
    //     {
    //         if(is_affine()) {
    //             return trapezoid_area(nodes_[0], nodes_[1], nodes_[3]);
    //         } else {
    //             Polygon<T, PhysicalDim> poly(false);
    //             poly.resize(8);

    //             for(int i = 0; i < NNodes; ++i) {
    //                 poly[i] = nodes_[i];
    //             }

    //             return poly.area();
    //         }
    //     }

    //     inline T reference_measure() const override { return 1.0; }

    // private:
    //     bool is_affine_;
    //     std::array<CoPoint, 8> nodes_;
    //     const Fun  fun_;
    //     const Grad grad_;
    //     const Hessian hessian_;
    // };

    // template<typename T, int PhysicalDim>
    // class Reference<Quad<T, 2, PhysicalDim>> {
    // public:
    //     // using Point = typename Quad<T, 2, PhysicalDim>::Point;
    //     static const int NNodes = 4;
        
    //     template<class Point, std::size_t Size>
    //     static void points(std::array<Point, Size> &nodes)
    //     {
    //         static_assert(Size >= 8, "size must be at least 8");
            
    //         Reference<Quad<T, 1, PhysicalDim>>::points(nodes);
            
    //         //p4
    //         nodes[4].x = 0.5;
    //         nodes[4].y = 0.0;

    //         //p5
    //         nodes[5].x = 1.0;
    //         nodes[5].y = 0.5;

    //         //p6
    //         nodes[6].x = 0.5;
    //         nodes[6].y = 1.0;

    //         //p7
    //         nodes[7].x = 0.0;
    //         nodes[7].y = 0.5;
    //     }

    //     inline constexpr static T measure() { return 1.0; }
    // };


    // ///////////////////////////////////////////////////////////////////////////////////////////////   

    // template<typename T, int PhysicalDim>
    // class MakePolygon<Quad<T, 0, PhysicalDim>> {
    // public:
    //     static void apply(const Quad<T, 0, PhysicalDim> &elem, Polygon<T, PhysicalDim> &poly) {
    //         poly.resize(4);

    //         for(int i = 0; i < 4; ++i) {
    //             poly[i] = elem.points()[i];
    //         }   
    //     }

    //     template<class Any>
    //     static void apply(const Elem<T, 2, PhysicalDim> &e, Any &poly)
    //     {
    //         auto e_ptr = dynamic_cast<const Quad<T, 1, PhysicalDim> *>(&e); assert(e_ptr);
    //         if(e_ptr) {
    //             apply(*e_ptr, poly);
    //         }
    //     }
    // };


    // template<typename T, int PhysicalDim>
    // class MakePolygon<Quad<T, 1, PhysicalDim>> {
    // public:
    //     static void apply(const Quad<T, 1, PhysicalDim> &elem, Polygon<T, PhysicalDim> &poly) {
    //         poly.resize(4);

    //         for(int i = 0; i < 4; ++i) {
    //             poly[i] = elem.node(i);
    //         }   
    //     }

    //     template<class Any>
    //     static void apply(const Elem<T, 2, PhysicalDim> &e, Any &poly)
    //     {
    //         auto e_ptr = dynamic_cast<const Quad<T, 1, PhysicalDim> *>(&e); assert(e_ptr);
    //         if(e_ptr) {
    //             apply(*e_ptr, poly);
    //         }
    //     }
    // };

    // template<typename T, int PhysicalDim>
    // class MakePolygon<Quad<T, 2, PhysicalDim>> {
    // public:
    //     static void apply(const Quad<T, 2, PhysicalDim> &elem, Polygon<T, PhysicalDim> &poly) {

    //         if(elem.is_affine()) {
    //             poly.resize(4);

    //             for(int i = 0; i < 4; ++i) {
    //                 poly[i] = elem.node(i);
    //             }  
    //         } else {
    //             poly.resize(8);

    //             for(int i = 0; i < 4; ++i) {
    //                 const auto i2 = i * 2;
    //                 poly[i2]   = elem.node(i);
    //                 poly[i2+1] = elem.node(4 + i);
    //             }  
    //         }
    //     }

    //     template<class Any>
    //     static void apply(const Elem<T, 2, PhysicalDim> &e, Any &poly)
    //     {
    //         auto e_ptr = dynamic_cast<const Quad<T, 2, PhysicalDim> *>(&e); assert(e_ptr);
    //         if(e_ptr) {
    //             apply(*e_ptr, poly);
    //         }
    //     }

    // };


    template<typename T, int Order, int PhysicalDim>
    class GaussQRule< Quad<T, Order, PhysicalDim> > {
    public:
        static bool get(const Integer order, Quadrature2<T> &q) {
            return Gauss::Quad::get(order, q);
        }
    };
}


#endif //MOONOLITH_ELEM_QUAD_HPP
