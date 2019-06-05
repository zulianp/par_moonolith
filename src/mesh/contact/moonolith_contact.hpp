#ifndef MOONOLITH_CONTACT_HPP
#define MOONOLITH_CONTACT_HPP

#include "moonolith_map_quadrature.hpp"
#include "moonolith_project_polygons.hpp"
#include "moonolith_project_convex_polygons.hpp"
#include "moonolith_transform.hpp"
#include "moonolith_shape.hpp"
#include "moonolith_project_line_segments.hpp"
#include "moonolith_project_polylines.hpp"
#include "moonolith_affine_contact.hpp"
#include "moonolith_warped_contact.hpp"

#include <memory>

namespace moonolith {

    template<typename T, int Dim>
    class Contact {
    public:
        AffineContact<T, Dim> affine;
        WarpedContact<T, Dim> warped;     
    };

}

#endif //MOONOLITH_CONTACT_HPP
