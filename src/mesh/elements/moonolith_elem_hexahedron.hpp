#ifndef MOONOLITH_ELEM_HEXAHEDRON_HPP
#define MOONOLITH_ELEM_HEXAHEDRON_HPP

#include "moonolith_elem.hpp"

namespace moonolith {

    template<typename T, int Order_, int CoDim_ = 3>
    class Hexahedron : public Elem<T, 3, CoDim_> {};

    template<typename T_, int CoDim_>
    class Hexahedron<T_, 1, CoDim_> final : public Elem<T_, 3, CoDim_> {
    public:
        static const int Order = 1;
        static const int Dim   = 3;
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
                // f = (1.0 - p.x) * (1.0 - p.y) * (1.0 - p.z);
                f[0] = [](const Point &p, Vector &g) {
                    g.x = -(1.0 - p.y) * (1.0 - p.z);
                    g.y = -(1.0 - p.x) * (1.0 - p.z);
                    g.z = -(1.0 - p.x) * (1.0 - p.y);
                };
    
                // f = p.x * (1.0 - p.y) * (1.0 - p.z);
                f[1] = [](const Point &p, Vector &g) {
                    g.x = (1.0 - p.y) * (1.0 - p.z);
                    g.y = -p.x * (1.0 - p.z);
                    g.z = -p.x * (1.0 - p.y);
                };
    
                // f = p.x * p.y * (1.0 - p.z);
                f[2] = [](const Point &p, Vector &g) {
                    g.x = p.y * (1.0 - p.z);
                    g.y = p.x * (1.0 - p.z);
                    g.z = -p.x * p.y;
                };
    
                // f = (1.0 - p.x) * p.y * (1.0 - p.z);
                f[3] = [](const Point &p, Vector &g) {
                    g.x = - p.y * (1.0 - p.z);
                    g.y = (1.0 - p.x) * (1.0 - p.z);
                    g.z = -(1.0 - p.x) * p.y;
                };
    
                // f = (1.0 - p.x) * (1.0 - p.y) * p.z;
                f[4] = [](const Point &p, Vector &g) {
                    g.x = -(1.0 - p.y) * p.z;
                    g.y = -(1.0 - p.x) * p.z;
                    g.z = (1.0 - p.x) * (1.0 - p.y);
                };
    
                // f = p.x * (1.0 - p.y) * p.z;
                f[5] = [](const Point &p, Vector &g) {
                    g.x = (1.0 - p.y) * p.z;
                    g.y = -p.x * p.z;
                    g.z = p.x * (1.0 - p.y);
                };
    
                // f = p.x * p.y * p.z;
                f[6] = [](const Point &p, Vector &g) {
                    g.x = p.y * p.z;
                    g.y = p.x * p.z;
                    g.z = p.x * p.y;
                };
    
                // f = (1.0 - p.x) * p.y * p.z;
                f[7] = [](const Point &p, Vector &g) {
                    g.x = -p.y * p.z;
                    g.y = (1.0 - p.x) * p.z;
                    g.z = (1.0 - p.x) * p.y;
                };
            }

            std::array<std::function<void (const Point &, Vector &)>, NNodes> f;
        };

        class Fun final {
        public:

            Fun()
            {
                f[0] = [](const Point &p) -> T {
                    return (1.0 - p.x) * (1.0 - p.y) * (1.0 - p.z);
                };

                f[1] = [](const Point &p) -> T {
                    return p.x * (1.0 - p.y) * (1.0 - p.z);
                };

                f[2] = [](const Point &p) -> T {
                    return p.x * p.y * (1.0 - p.z);
                };

                f[3] = [](const Point &p) -> T {
                    return (1.0 - p.x) * p.y * (1.0 - p.z);
                };

                f[4] = [](const Point &p) -> T {
                    return (1.0 - p.x) * (1.0 - p.y) * p.z;
                };

                f[5] = [](const Point &p) -> T {
                    return p.x * (1.0 - p.y) * p.z;
                };

                f[6] = [](const Point &p) -> T {
                    return p.x * p.y * p.z;
                };

                f[7] = [](const Point &p) -> T {
                    return (1.0 - p.x) * p.y * p.z;
                };

            }

            std::array<std::function<T (const Point &)>, NNodes> f;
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
            Affine<Hexahedron>::jacobian(*this, {0, 1, 3, 4}, J);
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
            IsoParametric<Hexahedron>::point(*this, p, q);
        }

        Hexahedron() : is_affine_(false) {}

        bool is_affine() const override { return is_affine_; }

        inline int n_nodes() const override { return NNodes; }

    private:
        bool is_affine_;
        std::array<CoPoint, NNodes> nodes_;
        const Fun  fun_;
        const Grad grad_;
    };


    template<typename T, int CoDim>
    class Reference<Hexahedron<T, 1, CoDim>> {
    public:
        using Point = typename Hexahedron<T, 1, CoDim>::Point;
        static const int NNodes = NNodes;
        
        template<std::size_t Size>
        static void points(std::array<Point, Size> &nodes)
        {
            static_assert(Size >= NNodes, "size must be at least NNodes");
            ///////////////////////
            // Lower nodes

            //p0
            nodes[0].x = 0.0;
            nodes[0].y = 0.0;
            nodes[0].z = 0.0;

            //p1
            nodes[1].x = 1.0;
            nodes[1].y = 0.0;
            nodes[1].z = 0.0;

            //p2
            nodes[2].x = 1.0;
            nodes[2].y = 1.0;
            nodes[2].z = 0.0;

            //p3
            nodes[3].x = 0.0;
            nodes[3].y = 1.0;
            nodes[3].z = 0.0;

            ///////////////////////

            //Upper nodes

            //p4
            nodes[4].x = 0.0;
            nodes[4].y = 0.0;
            nodes[4].z = 1.0;

            //p5
            nodes[5].x = 1.0;
            nodes[5].y = 0.0;
            nodes[5].z = 1.0;

            //p6
            nodes[6].x = 1.0;
            nodes[6].y = 1.0;
            nodes[6].z = 1.0;

            //p7
            nodes[7].x = 0.0;
            nodes[7].y = 1.0;
            nodes[7].z = 1.0;
        }
    };



    /////////////////////////////////////////////////////////////////////////////////////


}

#endif //MOONOLITH_ELEM_HEXAHEDRON_HPP
