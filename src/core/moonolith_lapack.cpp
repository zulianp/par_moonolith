#include "moonolith_lapack.hpp"

#ifdef MOONOLITH_HAVE_LAPACK

#include <algorithm>

extern "C" {
void dgesv_(const int* n,
            const int* nrhs,
            const double* a,
            const int* lda,
            const int* ipiv,
            const double* b,
            const int* ldb,
            const int* info);
}

namespace moonolith {

    bool LapackInverse<double>::init(const int rows, const T* mat) {
        rows_ = rows;
        this->mat_.resize(rows * rows);
        std::copy(mat, mat + this->mat_.size(), &this->mat_[0]);
        return true;
    }

    bool LapackInverse<double>::apply(const T* in, T* out, const int nrhs) {
        const int n = rows_;
        const int lda = rows_;
        const int ldb = rows_;
        std::vector<int> ipiv(rows_);
        int info;

        if (in != out) {
            std::copy(in, in + (n * nrhs), out);
        }

        dgesv_(&n, &nrhs, &mat_[0], &lda, &ipiv[0], out, &ldb, &info);
        return true;
    }
}  // namespace moonolith

#endif  // MOONOLITH_HAVE_LAPACK
