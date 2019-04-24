#ifndef MOONOLITH_ELEM_TRIANGLE_HPP
#define MOONOLITH_ELEM_TRIANGLE_HPP

#include "moonolith_elem.hpp"

//macros for simpler pattern matching
#define FUN_2(x) (2.0 * x * x)
#define FUN_3(x) (3.0 * x)
#define FUN_4(x) (4.0 * x)

#define D_2(x) (4.0 * x)
#define D_3(x) (3.0)
#define D_4(x) (4.0)

#define B_FUN_4(x, y) (4.0 * x * y)
#define D_B4dx(x, y)(4.0 * y)
#define D_B4dy(x, y)(4.0 * x)

#define FUN_4XX(x) B_FUN_4(x, x)
#define D_4XX(x) (8.0*x)


namespace moonolith {

    template<typename T, int Order_, int CoDim_>
    class Triangle : public Elem<T, 2, CoDim_> {};

    template<typename T_, int CoDim_>
    class Triangle<T_, 1, CoDim_> final : public Elem<T_, 2, CoDim_> {
    public:
        static const int Order = 1;
        static const int Dim   = 2;
        static const int CoDim = CoDim_;
        static const int NNodes = 3;

        using T = T_;

        using Vector   = moonolith::Vector<T, Dim>;
        using CoVector = moonolith::Vector<T, CoDim>;

        using Point   = moonolith::Vector<T, Dim>;
        using CoPoint = moonolith::Vector<T, CoDim>;

    private:

        class Grad final {
        public:
            Grad()
            {
                f[0] = [](const Point &p, Vector &g) {
                    g.x = -1.0;
                    g.y = -1.0;
                };

                f[1] = [](const Point &p, Vector &g) {
                    g.x = 1;
                    g.y = 0.0;
                };

                f[2] = [](const Point &p, Vector &g) {
                    g.x = 0.0;
                    g.y = 1.0;
                };
            }

            std::array<std::function<void (const Point &, Vector &)>, 3> f;
        };

        class Fun final {
        public:

            Fun()
            {
                f[0] = [](const Point &p) -> T {
                    return 1.0  - p.x - p.y;
                };

                f[1] = [](const Point &p) -> T {
                    return p.x;
                };

                f[2] = [](const Point &p) -> T {
                    return p.y;
                };
            }

            std::array<std::function<T (const Point &)>, 3> f;
        };

    public:

        T fun(const Integer i, const Point &p) override
        {
            return fun_.f[i](p);
        }

        void grad(const Integer i, const Point &p, Vector &g) override
        {
            grad_.f[i](p, g);
        }

        void jacobian(const Point &p, std::array<T, CoDim*Dim> &J) override
        {
            (void)p;
            affine_approx_jacobian(J);
        }

        void affine_approx_jacobian(std::array<T, CoDim*Dim> &J) override
        {
            Affine<Triangle>::jacobian(*this, J);
        }

        CoPoint &node(const Integer i) override
        {
            return nodes_[i];
        }

        const CoPoint &node(const Integer i) const override
        {
            return nodes_[i];
        }

        void point(const Point &p, CoPoint &q) override
        {
            IsoParametric<Triangle>::point(*this, p, q);
        }

        Triangle() {}

        bool is_affine() const override { return true; }


    private:
        std::array<CoPoint, 3> nodes_;
        const Fun  fun_;
        const Grad grad_;
    };


    template<typename T, int CoDim>
    class Reference<Triangle<T, 1, CoDim>> {
    public:
        using Point = typename Triangle<T, 1, CoDim>::Point;
        static const int NNodes = 3;
        
        template<int Size>
        static void points(const std::array<Point, Size> &nodes)
        {
            static_assert(Size >= 3, "size must be at least 3");
            //p0
            nodes[0].x = 0.0;
            nodes[0].y = 0.0;

            //p1
            nodes[1].x = 1.0;
            nodes[1].y = 0.0;

            //p2
            nodes[2].x = 0.0;
            nodes[2].y = 1.0;
        }
    };

    template<typename T_, int CoDim_>
    class Triangle<T_, 2, CoDim_> final : public Elem<T_, 2, CoDim_> {
    public:
        static const int Order = 2;
        static const int Dim   = 2;
        static const int CoDim = CoDim_;
        static const int NNodes = 6;

        using T = T_;

        using Vector   = moonolith::Vector<T, Dim>;
        using CoVector = moonolith::Vector<T, CoDim>;

        using Point   = moonolith::Vector<T, Dim>;
        using CoPoint = moonolith::Vector<T, CoDim>;

    private:

        class Grad final {
        public:
            Grad()
            {
                f[0] = [](const Point &p, Vector &g) {
                    g.x = -D_3(p.x) + D_2(p.x) + D_B4dx(p.x, p.y);
                    g.y = -D_3(p.y) + D_2(p.y) + D_B4dy(p.x, p.y);
                };

                f[1] = [](const Point &p, Vector &g) {
                    g.x = D_2(p.x) - 1.0;
                    g.y = 0.0;
                };

                f[2] = [](const Point &p, Vector &g) {
                    g.x = 0.0;
                    g.y = D_2(p.y) - 1.0;
                };

                f[3] = [](const Point &p, Vector &g) {
                    g.x = D_4(p.x) - D_4XX(p.x) - D_B4dx(p.x, p.y);
                    g.y = D_B4dy(p.x, p.y);
                };

                f[4] = [](const Point &p, Vector &g) {
                    g.x = D_B4dx(p.x, p.y);
                    g.y = D_B4dy(p.x, p.y);
                };

                f[5] = [](const Point &p, Vector &g) {
                    g.x = D_B4dx(p.x, p.y);
                    g.y = D_4(p.y) - D_B4dy(p.x, p.y) - D_4XX(p.y);
                };
            }

            std::array<std::function<void (const Point &, Vector &)>, 6> f;
        };

        class Fun final {
        public:

            Fun()
            {
                f[0] = [](const Point &p) -> T {
                    return 1.0 - FUN_3(p.x) - FUN_3(p.y) + FUN_2(p.x) + FUN_2(p.y) + B_FUN_4(p.x, p.y);
                };

                f[1] = [](const Point &p) -> T {
                    return FUN_2(p.x) - p.x;
                };

                f[2] = [](const Point &p) -> T {
                    return FUN_2(p.y) - p.y;
                };

                f[3] = [](const Point &p) -> T {
                    return FUN_4(p.x) - FUN_4XX(p.x) - B_FUN_4(p.x, p.y);
                };

                f[4] = [](const Point &p) -> T {
                    return B_FUN_4(p.x, p.y);
                };

                f[5] = [](const Point &p) -> T {
                    return FUN_4(p.y) - B_FUN_4(p.x, p.y) - FUN_4XX(p.y);
                };
            }

            std::array<std::function<T (const Point &)>, 6> f;
        };

    public:

        T fun(const Integer i, const Point &p) override
        {
            return fun_.f[i](p);
        }

        void grad(const Integer i, const Point &p, Vector &g) override
        {
            grad_.f[i](p, g);
        }

        void jacobian(const Point &p, std::array<T, CoDim*Dim> &J) override
        {
            if(is_affine()) {
                affine_approx_jacobian(J);
                return;
            }

            IsoParametric<Triangle>::jacobian(*this, p, J);
        }

        void affine_approx_jacobian(std::array<T, CoDim*Dim> &J) override
        {
           Affine<Triangle>::jacobian(*this, J);
        }

        CoPoint &node(const Integer i) override
        {
            return nodes_[i];
        }

        const CoPoint &node(const Integer i) const override
        {
            return nodes_[i];
        }

        void point(const Point &p, CoPoint &q) override
        {
            IsoParametric<Triangle>::point(*this, p, q);
        }

        Triangle() : is_affine_(false) {}

        bool is_affine() const override { return is_affine_; }

        inline void set_affine(const bool val)
        {
            is_affine_ = val;
        }

    private:
        bool is_affine_;
        std::array<CoPoint, 6> nodes_;
        const Fun  fun_;
        const Grad grad_;
    };


    template<typename T, int CoDim>
    class Reference<Triangle<T, 2, CoDim>> {
    public:
        using Point = typename Triangle<T, 2, CoDim>::Point;
        static const int NNodes = 6;
        
        template<int Size>
        static void points(const std::array<Point, Size> &nodes)
        {
            static_assert(Size >= 6, "size must be at least 6");
          
             Reference<Triangle<T, 1, CoDim>>::points(nodes);

             //p3
             nodes[3].x = 0.5;
             nodes[3].y = 0.0;

             //p4
             nodes[4].x = 0.5;
             nodes[4].y = 0.5;

             //p5
             nodes[5].x = 0.0;
             nodes[5].y = 0.5;
        }
    };



}


//clean up macros
#undef FUN_2
#undef FUN_3
#undef FUN_4

#undef D_2
#undef D_3
#undef D_4

#undef B_FUN_4
#undef D_B4dx
#undef D_B4dy

#undef FUN_4XX
#undef D_4XX

#endif //MOONOLITH_ELEM_TRIANGLE_HPP
