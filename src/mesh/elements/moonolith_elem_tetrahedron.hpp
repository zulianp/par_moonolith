#ifndef MOONOLITH_ELEM_TETRAHEDRON_HPP
#define MOONOLITH_ELEM_TETRAHEDRON_HPP

#include "moonolith_elem.hpp"

namespace moonolith {

    template<typename T, int Order_, int CoDim_ = 3>
    class Tetrahedron : public Elem<T, 3, CoDim_> {};

    template<typename T_, int CoDim_>
    class Tetrahedron<T_, 1, CoDim_> final : public Elem<T_, 3, CoDim_> {
    public:
        static const int Order = 1;
        static const int Dim   = 3;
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
                    g.x = -1.0;
                    g.y = -1.0;
                    g.z = -1.0;
                };

                f[1] = [](const Point &p, Vector &g) {
                    g.x = 1;
                    g.y = 0.0;
                    g.z = 0.0;
                };

                f[2] = [](const Point &p, Vector &g) {
                    g.x = 0.0;
                    g.y = 1.0;
                    g.z = 0.0;
                };

                f[3] = [](const Point &p, Vector &g) {
                    g.x = 0.0;
                    g.y = 0.0;
                    g.z = 1.0;
                };
            }

            std::array<std::function<void (const Point &, Vector &)>, 4> f;
        };

        class Fun final {
        public:

            Fun()
            {
                f[0] = [](const Point &p) -> T {
                    return 1.0 - p.x - p.y - p.z;
                };

                f[1] = [](const Point &p) -> T {
                    return p.x;
                };

                f[2] = [](const Point &p) -> T {
                    return p.y;
                };

                f[3] = [](const Point &p) -> T {
                    return p.z;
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

       void hessian(const Integer i, const Point &p, std::array<T, Dim*Dim> &H)
       {
           std::fill(std::begin(H), std::end(H), 0.0);
       }

        void jacobian(const Point &p, std::array<T, CoDim*Dim> &J) override
        {
            (void)p;
            affine_approx_jacobian(J);
        }

        void affine_approx_jacobian(std::array<T, CoDim*Dim> &J) override
        {
            Affine<Tetrahedron>::jacobian(*this, J);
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
            IsoParametric<Tetrahedron>::point(*this, p, q);
        }

        Tetrahedron() {}

        bool is_affine() const override { return true; }


    private:
        std::array<CoPoint, 4> nodes_;
        const Fun  fun_;
        const Grad grad_;
    };


    template<typename T, int CoDim>
    class Reference<Tetrahedron<T, 1, CoDim>> {
    public:
        using Point = typename Tetrahedron<T, 1, CoDim>::Point;
        static const int NNodes = 4;
        
        template<std::size_t Size>
        static void points(std::array<Point, Size> &nodes)
        {
            static_assert(Size >= NNodes, "size must be at least 4");
            //p0
            nodes[0].x = 0.0;
            nodes[0].y = 0.0;
            nodes[0].z = 0.0;

            //p1
            nodes[1].x = 1.0;
            nodes[1].y = 0.0;
            nodes[1].z = 0.0;

            //p2
            nodes[2].x = 0.0;
            nodes[2].y = 1.0;
            nodes[2].z = 0.0;

            //p3
            nodes[3].x = 0.0;
            nodes[3].y = 0.0;
            nodes[3].z = 1.0;
        }
    };



    /////////////////////////////////////////////////////////////////////////////////////


    // template<typename T_, int CoDim_>
    // class Tetrahedron<T_, 2, CoDim_> final : public Elem<T_, 3, CoDim_> {
    // public:
    //     static const int Order = 2;
    //     static const int Dim   = 3;
    //     static const int CoDim = CoDim_;
    //     static const int NNodes = 10;

    //     using T = T_;

    //     using Vector   = moonolith::Vector<T, Dim>;
    //     using CoVector = moonolith::Vector<T, CoDim>;

    //     using Point   = moonolith::Vector<T, Dim>;
    //     using CoPoint = moonolith::Vector<T, CoDim>;

    // private:

    //     class Grad final {
    //     public:
    //         Grad()
    //         {
    //             // f[0] = [](const Point &p, Vector &g) {
    //             //     g.x = -1.0;
    //             //     g.y = -1.0;
    //             //     g.z = -1.0;
    //             // };

    //             // f[1] = [](const Point &p, Vector &g) {
    //             //     g.x = 1;
    //             //     g.y = 0.0;
    //             //     g.z = 0.0;
    //             // };

    //             // f[2] = [](const Point &p, Vector &g) {
    //             //     g.x = 0.0;
    //             //     g.y = 1.0;
    //             //     g.z = 0.0;
    //             // };

    //             // f[3] = [](const Point &p, Vector &g) {
    //             //     g.x = 0.0;
    //             //     g.y = 0.0;
    //             //     g.z = 1.0;
    //             // };
    //         }

    //         std::array<std::function<void (const Point &, Vector &)>, NNodes> f;
    //     };

    //     class Fun final {
    //     public:

    //         Fun()
    //         {
    //             // f[0] = [](const Point &p) -> T {
    //             //     return 1.0 - p.x - p.y - p.z;
    //             // };

    //             // f[1] = [](const Point &p) -> T {
    //             //     return p.x;
    //             // };

    //             // f[2] = [](const Point &p) -> T {
    //             //     return p.y;
    //             // };

    //             // f[3] = [](const Point &p) -> T {
    //             //     return p.z;
    //             // };
    //         }

    //         std::array<std::function<T (const Point &)>, NNodes> f;
    //     };

    // public:

    //     T fun(const Integer i, const Point &p) override
    //     {
    //         return fun_.f[i](p);
    //     }

    //     void grad(const Integer i, const Point &p, Vector &g) override
    //     {
    //         grad_.f[i](p, g);
    //     }

    //    void hessian(const Integer i, const Point &p, std::array<T, Dim*Dim> &H)
    //    {
    //        std::fill(std::begin(H), std::end(H), 0.0);
    //    }

    //     void jacobian(const Point &p, std::array<T, CoDim*Dim> &J) override
    //     {
    //         (void)p;
    //         affine_approx_jacobian(J);
    //     }

    //     void affine_approx_jacobian(std::array<T, CoDim*Dim> &J) override
    //     {
    //         Affine<Tetrahedron>::jacobian(*this, J);
    //     }

    //     CoPoint &node(const Integer i) override
    //     {
    //         return nodes_[i];
    //     }

    //     const CoPoint &node(const Integer i) const override
    //     {
    //         return nodes_[i];
    //     }

    //     void point(const Point &p, CoPoint &q) override
    //     {
    //         IsoParametric<Tetrahedron>::point(*this, p, q);
    //     }

    //     Tetrahedron() : is_affine_(false) {}

    //     bool is_affine() const override { return is_affine_; }


    // private:
    //     bool is_affine_;
    //     std::array<CoPoint, NNodes> nodes_;
    //     const Fun  fun_;
    //     const Grad grad_;
    // };


}

#endif //MOONOLITH_ELEM_TETRAHEDRON_HPP
