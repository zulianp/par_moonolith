#include "moonolith_contact.hpp"

namespace moonolith {
    template class AffineContact<double, 2>;
    template class AffineContact<double, 3>;

    template class WarpedContact<double, 2>;
    template class WarpedContact<double, 3>;
}
