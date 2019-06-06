#ifndef MOONOLITH_L2_ASSEMBLER_HPP
#define MOONOLITH_L2_ASSEMBLER_HPP

#include "moonolith_map_quadrature.hpp"
#include "moonolith_project_polygons.hpp"
#include "moonolith_project_convex_polygons.hpp"
#include "moonolith_transform.hpp"
#include "moonolith_iso_parametric_transform.hpp"
#include "moonolith_shape.hpp"
#include "moonolith_project_line_segments.hpp"
#include "moonolith_project_polylines.hpp"
#include "moonolith_affine_contact.hpp"
#include "moonolith_warped_contact.hpp"
#include "moonolith_fe.hpp"
#include "moonolith_elem_dual.hpp"
#include "moonolith_elem_shape.hpp"
#include "moonolith_build_quadrature.hpp"
#include "moonolith_polygon.hpp"

#include <string>

namespace moonolith {

    template<typename T, int CoDim, int MasterDim = CoDim, int SlaveDim = CoDim>
    class BuildQuadratureAffine {};

    ///@brief template method for building quadrature on physical element and mapping it to the reference element
    template<
        class MasterGeom,
        class SlaveGeom,
        class QReference,
        class QPhysical,
        class MasterTransform,
        class SlaveTransform = MasterTransform>
    class BuildQuadratureAffineInReference {
    public:
        //INPUT
        MasterGeom master;
        SlaveGeom slave;
        QReference q_rule;
        std::shared_ptr<MasterTransform> trafo_master; 
        std::shared_ptr<SlaveTransform>  trafo_slave;

        //OUTPUT
        QPhysical  q_physical;
        QReference q_master;
        QReference q_slave;

        bool compute()
        {
            assert(trafo_master);
            assert(trafo_slave);

            if(!build_q.apply(q_rule, master, slave, q_physical)) {
                return false;
            }

            auto n_qp = q_physical.n_points();

            q_master.resize(n_qp);
            q_slave.resize(n_qp);

            bool ok_master = true, ok_slave = true, ok = true;
            for(std::size_t k = 0; k < n_qp; ++k) {
                ok_master = trafo_master->apply_inverse(q_physical.point(k), q_master.point(k)); assert(ok_master);
                ok_slave  = trafo_slave->apply_inverse(q_physical.point(k), q_slave.point(k)); assert(ok_slave);

                if(!ok_master || !ok_slave) {
                    ok = false;
                    break;
                }
            }

            return ok;
        }

    private:
        BuildQuadrature<MasterGeom, SlaveGeom> build_q;
    };

    //line domain of integration
    template<typename T, int CoDim>
    class BuildQuadratureAffine<T, CoDim, 1, 1> 
    : BuildQuadratureAffineInReference< 
        Line<T, CoDim>,
        Line<T, CoDim>,
        Quadrature<T, 1>,
        Quadrature<T, CoDim>,
        Transform<T, 1, CoDim>
        > 
    {};

    //polygonal domain of integration
    template<typename T, int CoDim>
    class BuildQuadratureAffine<T, CoDim, 2, 2> 
    : BuildQuadratureAffineInReference< 
        Polygon<T, CoDim>,
        Polygon<T, CoDim>,
        Quadrature<T, 2>,
        Quadrature<T, CoDim>,
        Transform<T, 2, CoDim>
        > 
    {};

    //polyhedral domain of integration
    template<typename T>
    class BuildQuadratureAffine<T, 3, 3, 3> 
    : BuildQuadratureAffineInReference< 
        Polyhedron<T>,
        Polyhedron<T>,
        Quadrature<T, 3>,
        Quadrature<T, 3>,
        Transform<T, 3, 3>
        > 
    {};

    //mixed manifold dimensions
    template<typename T>
    class BuildQuadratureAffine<T, 3, 3, 2> 
    : BuildQuadratureAffineInReference< 
        Polyhedron<T>,
        Polygon<T, 3>,
        Quadrature<T, 2>,
        Quadrature<T, 3>,
        Transform<T, 3, 3>,
        Transform<T, 2, 3>
        > 
    {};

    template<typename T>
    class BuildQuadratureAffine<T, 2, 2, 1> 
    : BuildQuadratureAffineInReference< 
        Polygon<T, 2>,
        Line<T, 2>,
        Quadrature<T, 1>,
        Quadrature<T, 2>,
        Transform<T, 2, 2>,
        Transform<T, 1, 2>
        > 
    {};

    //TODO
    template<typename T, int CoDim>
    class Transfer {
    public:
        virtual ~Transfer() {}
    };

    template<class MasterElem, class SlaveElem>
    class L2Transfer : public Transfer<typename SlaveElem::T, SlaveElem::CoDim> {
    public:
        using T = typename SlaveElem::T;
        static const int Dim          = SlaveElem::Dim;
        static const int CoDim        = SlaveElem::CoDim;
        static const int NMasterNodes = MasterElem::NNodes;
        static const int NSlaveNodes  = SlaveElem::NNodes;

        using AffineTrafo = moonolith::AffineTransform<T, Dim, CoDim>;
        using Shape       = moonolith::Shape<T, Dim, CoDim>;
        using Vector      = moonolith::Vector<T, Dim>;
        using CoVector    = moonolith::Vector<T, CoDim>;

    };

}

#endif //MOONOLITH_L2_ASSEMBLER_HPP
