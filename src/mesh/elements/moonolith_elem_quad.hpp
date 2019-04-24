#ifndef MOONOLITH_ELEM_QUAD_HPP
#define MOONOLITH_ELEM_QUAD_HPP

#include "moonolith_elem.hpp"

#define F_MINUS(x) (1.0-x)
#define F_PLUS(x)  (x)
#define D_MINUS(x) (-1.0)
#define D_PLUS(x) (1.0)

namespace moonolith {

    template<typename T, int Order_, int CoDim_>
    class Quad : public Elem<T, 2, CoDim_> {};

    template<typename T_, int CoDim_>
    class Quad<T_, 1, CoDim_> final : public Elem<T_, 2, CoDim_> {
    public:
        static const int Order = 1;
        static const int Dim   = 2;
        static const int CoDim = CoDim_;
        static const int NNodes = 4;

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
                   g.x = D_MINUS(p.x) * F_MINUS(p.y);
                   g.y = F_MINUS(p.x) * D_MINUS(p.y);
                };

                f[1] = [](const Point &p, Vector &g) {
                   g.x = D_PLUS(p.x) * F_MINUS(p.y);
                   g.y = F_PLUS(p.x) * D_MINUS(p.y);
                };

                f[2] = [](const Point &p, Vector &g) {
                    g.x = D_PLUS(p.x) * F_PLUS(p.y);
                    g.y = F_PLUS(p.x) * D_PLUS(p.y);
                };

                f[3] = [](const Point &p, Vector &g) {
                    g.x = D_MINUS(p.x) * F_PLUS(p.y);
                    g.y = F_MINUS(p.x) * D_PLUS(p.y);
                };
            }

            std::array<std::function<void (const Point &, Vector &)>, 4> f;
        };

        class Fun final {
        public:

            Fun()
            {
                f[0] = [](const Point &p) -> T {
                    return F_MINUS(p.x) * F_MINUS(p.y);
                };

                f[1] = [](const Point &p) -> T {
                    return  F_PLUS(p.x) * F_MINUS(p.y);
                };

                f[2] = [](const Point &p) -> T {
                    return F_PLUS(p.x) * F_PLUS(p.y);
                };

                f[3] = [](const Point &p) -> T {
                    return F_MINUS(p.x) * F_PLUS(p.y);
                };
            }

            std::array<std::function<T (const Point &)>, 4> f;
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
            Affine<Quad>::jacobian(*this, J);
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
            IsoParametric<Quad>::point(*this, p, q);
        }

        Quad() {}

        bool is_affine() const override { return true; }


    private:
        std::array<CoPoint, 4> nodes_;
        const Fun  fun_;
        const Grad grad_;
    };

    template<typename T_, int CoDim_>
    class Quad<T_, 2, CoDim_> final : public Elem<T_, 2, CoDim_> {
    public:
        static const int Order = 2;
        static const int Dim   = 2;
        static const int CoDim = CoDim_;
        static const int NNodes = 8;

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
                // f[0] = [](const Point &p, Vector &g) {
                //     g.x = -D_3(p.x) + D_2(p.x) + D_B4dx(p.x, p.y);
                //     g.y = -D_3(p.y) + D_2(p.y) + D_B4dy(p.x, p.y);
                // };

                // f[1] = [](const Point &p, Vector &g) {
                //     g.x = D_2(p.x) - 1.0;
                //     g.y = 0.0;
                // };

                // f[2] = [](const Point &p, Vector &g) {
                //     g.x = 0.0;
                //     g.y = D_2(p.y) - 1.0;
                // };

                // f[3] = [](const Point &p, Vector &g) {
                //     g.x = D_4(p.x) - D_4XX(p.x) - D_B4dx(p.x, p.y);
                //     g.y = D_B4dy(p.x, p.y);
                // };

                // f[4] = [](const Point &p, Vector &g) {
                //     g.x = D_B4dx(p.x, p.y);
                //     g.y = D_B4dy(p.x, p.y);
                // };

                // f[5] = [](const Point &p, Vector &g) {
                //     g.x = D_B4dx(p.x, p.y);
                //     g.y = D_4(p.y) - D_B4dy(p.x, p.y) - D_4XX(p.y);
                // };
            }

            std::array<std::function<void (const Point &, Vector &)>, 8> f;
        };

        class Fun final {
        public:

            Fun()
            {

                //corners

                f[0] = [](const Point &p) -> T {
                    return 0.5 * (1.0 - p.x) * (p.y - 1.0) * (p.x + p.y - 0.5);
                };

                f[1] = [](const Point &p) -> T {
                    return 0.5 * p.x * (p.y - 1.0) * (p.y - p.x + 0.5);
                };

                f[2] = [](const Point &p) -> T {
                    return 0.5 * p.x * p.y * (p.x + p.y - 3.0/2.0);
                };

                f[3] = [](const Point &p) -> T {
                    return 0.5 * p.y * (p.x - 1.0) * (p.x - p.y + 0.5);
                };

                //edges

                f[4] = [](const Point &p) -> T {
                    return (1.0 - p.y) * 2.0 * (p.x - p.x*p.x);
                };

                f[5] = [](const Point &p) -> T {
                    return p.x * 2.0 * (p.y - p.y*p.y);
                };

                f[6] = [](const Point &p) -> T {
                    return p.y * 2.0 * (p.x - p.x*p.x);
                };

                f[7] = [](const Point &p) -> T {
                    return (1.0 - p.x) * 2.0 * (p.y - p.y*p.y);
                };

            }

            std::array<std::function<T (const Point &)>, 8> f;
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

            IsoParametric<Quad>::jacobian(*this, p, J);
        }

        void affine_approx_jacobian(std::array<T, CoDim*Dim> &J) override
        {
           Affine<Quad>::jacobian(*this, J);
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
            IsoParametric<Quad>::point(*this, p, q);
        }

        Quad() : is_affine_(false) {}

        bool is_affine() const override { return is_affine_; }

        inline void set_affine(const bool val)
        {
            is_affine_ = val;
        }

    private:
        bool is_affine_;
        std::array<CoPoint, 8> nodes_;
        const Fun  fun_;
        const Grad grad_;
    };

}

//clean macros
#undef F_MINUS
#undef F_PLUS
#undef D_MINUS
#undef D_PLUS


#endif //MOONOLITH_ELEM_QUAD_HPP
