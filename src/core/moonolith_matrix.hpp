#ifndef MOONOLITH_MATRIX_HPP
#define MOONOLITH_MATRIX_HPP

#include "par_moonolith_config.hpp"
#include "moonolith_vector.hpp"
#include "moonolith_static_math.hpp"
#include "moonolith_expanding_array.hpp"
#include "moonolith_geo_algebra.hpp"

#include <cassert>
#include <array>
#include <algorithm>
#include <initializer_list>

namespace moonolith {
    template<typename T, std::size_t Rows, std::size_t Cols>
    bool pseudo_invert(const std::array<T, Rows*Cols> &in, std::array<T, Cols*Rows> &out);


    template<typename T>
    inline T det(const std::array<T, 1> &mat)
    {
        return mat[0];
    }

    template<typename T>
    bool invert(const std::array<T, 1> &mat, std::array<T, 1> &mat_inv)
    {
        if(mat[0] == 0.) return false;
        mat_inv[0] = 1./mat[0];
        return true;
    }

    template<typename T>
    inline T det(const std::array<T, 4> &mat)
    {
        return mat[0] * mat[3] - mat[2] * mat[1];
    }

    template<typename T>
    bool invert(const std::array<T, 4> &mat, std::array<T, 4> &mat_inv, const T &det)
    {
        mat_inv[0] =  mat[3]/det;
        mat_inv[1] = -mat[1]/det;
        mat_inv[2] = -mat[2]/det;
        mat_inv[3] =  mat[0]/det;
        return true;
    }

    template<typename T>
    bool invert(const std::array<T, 4> &mat, std::array<T, 4> &mat_inv)
    {
        return invert(mat, mat_inv, det(mat));
    }

    template<typename T>
    inline T det(const std::array<T, 9> &mat)
    {
        return mat[0] * mat[4] * mat[8]  +
               mat[1] * mat[5] * mat[6]  +
               mat[2] * mat[3] * mat[7]  -
               mat[0] * mat[5] * mat[7]  -
               mat[1] * mat[3] * mat[8]  -
               mat[2] * mat[4] * mat[6];
    }

    template<typename T>
    bool invert(const std::array<T, 9> &mat, std::array<T, 9> &mat_inv, const T &det)
    {
        assert(det != 0.);
        
        if(det == 0.) {
            return false;
        }

        mat_inv[0] = ( mat[4] * mat[8] - mat[5] * mat[7] )/det;
        mat_inv[1] = ( mat[2] * mat[7] - mat[1] * mat[8] )/det;
        mat_inv[2] = ( mat[1] * mat[5] - mat[2] * mat[4] )/det;
        mat_inv[3] = ( mat[5] * mat[6] - mat[3] * mat[8] )/det;
        mat_inv[4] = ( mat[0] * mat[8] - mat[2] * mat[6] )/det;
        mat_inv[5] = ( mat[2] * mat[3] - mat[0] * mat[5] )/det;
        mat_inv[6] = ( mat[3] * mat[7] - mat[4] * mat[6] )/det;
        mat_inv[7] = ( mat[1] * mat[6] - mat[0] * mat[7] )/det;
        mat_inv[8] = ( mat[0] * mat[4] - mat[1] * mat[3] )/det;
        return true;
    }

    template<typename T>
    bool invert(const std::array<T, 9> &mat, std::array<T, 9> &mat_inv)
    {
        return invert(mat, mat_inv, moonolith::det(mat));
    }

    template<typename T>
    bool invert(const std::array<T, 16> &m, std::array<T, 16> &inv, T &det)
    {
        inv[0] = m[5]  * m[10] * m[15] - 
                 m[5]  * m[11] * m[14] - 
                 m[9]  * m[6]  * m[15] + 
                 m[9]  * m[7]  * m[14] +
                 m[13] * m[6]  * m[11] - 
                 m[13] * m[7]  * m[10];

        inv[4] = -m[4]  * m[10] * m[15] + 
                  m[4]  * m[11] * m[14] + 
                  m[8]  * m[6]  * m[15] - 
                  m[8]  * m[7]  * m[14] - 
                  m[12] * m[6]  * m[11] + 
                  m[12] * m[7]  * m[10];

        inv[8] = m[4]  * m[9] * m[15] - 
                 m[4]  * m[11] * m[13] - 
                 m[8]  * m[5] * m[15] + 
                 m[8]  * m[7] * m[13] + 
                 m[12] * m[5] * m[11] - 
                 m[12] * m[7] * m[9];

        inv[12] = -m[4]  * m[9] * m[14] + 
                   m[4]  * m[10] * m[13] +
                   m[8]  * m[5] * m[14] - 
                   m[8]  * m[6] * m[13] - 
                   m[12] * m[5] * m[10] + 
                   m[12] * m[6] * m[9];

        inv[1] = -m[1]  * m[10] * m[15] + 
                  m[1]  * m[11] * m[14] + 
                  m[9]  * m[2] * m[15] - 
                  m[9]  * m[3] * m[14] - 
                  m[13] * m[2] * m[11] + 
                  m[13] * m[3] * m[10];

        inv[5] = m[0]  * m[10] * m[15] - 
                 m[0]  * m[11] * m[14] - 
                 m[8]  * m[2] * m[15] + 
                 m[8]  * m[3] * m[14] + 
                 m[12] * m[2] * m[11] - 
                 m[12] * m[3] * m[10];

        inv[9] = -m[0]  * m[9] * m[15] + 
                  m[0]  * m[11] * m[13] + 
                  m[8]  * m[1] * m[15] - 
                  m[8]  * m[3] * m[13] - 
                  m[12] * m[1] * m[11] + 
                  m[12] * m[3] * m[9];

        inv[13] = m[0]  * m[9] * m[14] - 
                  m[0]  * m[10] * m[13] - 
                  m[8]  * m[1] * m[14] + 
                  m[8]  * m[2] * m[13] + 
                  m[12] * m[1] * m[10] - 
                  m[12] * m[2] * m[9];

        inv[2] = m[1]  * m[6] * m[15] - 
                 m[1]  * m[7] * m[14] - 
                 m[5]  * m[2] * m[15] + 
                 m[5]  * m[3] * m[14] + 
                 m[13] * m[2] * m[7] - 
                 m[13] * m[3] * m[6];

        inv[6] = -m[0]  * m[6] * m[15] + 
                  m[0]  * m[7] * m[14] + 
                  m[4]  * m[2] * m[15] - 
                  m[4]  * m[3] * m[14] - 
                  m[12] * m[2] * m[7] + 
                  m[12] * m[3] * m[6];

        inv[10] = m[0]  * m[5] * m[15] - 
                  m[0]  * m[7] * m[13] - 
                  m[4]  * m[1] * m[15] + 
                  m[4]  * m[3] * m[13] + 
                  m[12] * m[1] * m[7] - 
                  m[12] * m[3] * m[5];

        inv[14] = -m[0]  * m[5] * m[14] + 
                   m[0]  * m[6] * m[13] + 
                   m[4]  * m[1] * m[14] - 
                   m[4]  * m[2] * m[13] - 
                   m[12] * m[1] * m[6] + 
                   m[12] * m[2] * m[5];

        inv[3] = -m[1] * m[6] * m[11] + 
                  m[1] * m[7] * m[10] + 
                  m[5] * m[2] * m[11] - 
                  m[5] * m[3] * m[10] - 
                  m[9] * m[2] * m[7] + 
                  m[9] * m[3] * m[6];

        inv[7] = m[0] * m[6] * m[11] - 
                 m[0] * m[7] * m[10] - 
                 m[4] * m[2] * m[11] + 
                 m[4] * m[3] * m[10] + 
                 m[8] * m[2] * m[7] - 
                 m[8] * m[3] * m[6];

        inv[11] = -m[0] * m[5] * m[11] + 
                   m[0] * m[7] * m[9] + 
                   m[4] * m[1] * m[11] - 
                   m[4] * m[3] * m[9] - 
                   m[8] * m[1] * m[7] + 
                   m[8] * m[3] * m[5];

        inv[15] = m[0] * m[5] * m[10] - 
                  m[0] * m[6] * m[9] - 
                  m[4] * m[1] * m[10] + 
                  m[4] * m[2] * m[9] + 
                  m[8] * m[1] * m[6] - 
                  m[8] * m[2] * m[5];

        det = m[0] * inv[0] + m[1] * inv[4] + m[2] * inv[8] + m[3] * inv[12];

        if (det == 0)
            return false;

        const T inv_det = 1.0 / det;

        for (int i = 0; i < 16; i++) {
            inv[i] *= inv_det;
        }

        return true;
    }

    template<typename T>
    bool invert(const std::array<T, 16> &m, std::array<T, 16> &inv)
    {
        T det;
        return invert(m, inv, det);
    }

    template<typename T, std::size_t Rows, std::size_t Cols> 
    void mat_T_mat_mul(
        const std::array<T, Rows*Cols> &in,
        std::array<T, Cols*Cols> &out)
    {
        std::fill(std::begin(out), std::end(out), 0);

        for(std::size_t i = 0; i < Cols; ++i) {
            auto offset_i = i * Cols;
            
            for(std::size_t j = 0; j < Cols; ++j) {
                auto offset_ij = offset_i + j;
                
                for(std::size_t k = 0; k < Rows; ++k) {
                    auto offset_kj = k * Cols + i;
                    auto offset_ik = k * Cols + j;
                    out[offset_ij] += in[offset_kj] * in[offset_ik];
                }
            }
        }
    }

    template<typename T, std::size_t Rows, std::size_t N, std::size_t Cols> 
    void mat_mat_mul(
        const std::array<T, Rows*N> &left,
        const std::array<T, N*Cols> &right,
        std::array<T, Rows*Cols> &out)
    {
        std::fill(std::begin(out), std::end(out), 0);

        for(std::size_t i = 0; i < Rows; ++i) {
            auto offset_i = i * Rows;
            
            for(std::size_t j = 0; j < Cols; ++j) {
                auto offset_ij = offset_i + j;
                
                for(std::size_t k = 0; k < N; ++k) {
                    auto offset_kj = k * N + j;
                    auto offset_ik = i * N + k;
                    
                    out[offset_ij] += left[offset_ik] * right[offset_kj];
                }
            }
        }
    }

    template<typename T, std::size_t Rows, std::size_t Cols> 
    void mat_vec_mul(
        const std::array<T, Rows*Cols> &mat,
        const Vector<T, Cols> &in,
         Vector<T, Rows> &out
        )
    {
        for(std::size_t i = 0; i < Rows; ++i) {
            auto offset_i = i * Cols;

            auto &val = out[i];
            val = 0.0;
            
            for(std::size_t j = 0; j < Cols; ++j) {
                val += mat[offset_i + j] * in[j];
            }
        }
    }

    template<typename T, std::size_t Rows, std::size_t Cols> 
    void mat_T_vec_mul(
        const std::array<T, Rows*Cols> &mat,
        const Vector<T, Rows> &in,
         Vector<T, Cols> &out
        )
    {
        for(std::size_t j = 0; j < Cols; ++j) {
            // auto offset_i = i * Cols;

            auto &val = out[j];
            val = 0.0;
            
            for(std::size_t i = 0; i < Rows; ++i) {
                auto offset_i = i * Cols;
                val += mat[offset_i + j] * in[i];
            }
        }
    }

    template<typename T, std::size_t Rows, std::size_t N, std::size_t Cols> 
    void mat_mat_T_mul(
        const std::array<T, Rows * N> &left,
        const std::array<T, Cols * N> &right,
        std::array<T, Rows*Cols> &out)
    {
        std::fill(std::begin(out), std::end(out), 0);

        for(std::size_t i = 0; i < Rows; ++i) {
            auto offset_i = i * Cols;
            
            for(std::size_t j = 0; j < Cols; ++j) {
                auto offset_ij = offset_i + j;
                
                for(std::size_t k = 0; k < N; ++k) {
                    auto offset_ik = i * N + k;
                    auto offset_kj = j * N + k;
                    
                    out[offset_ij] += left[offset_ik] * right[offset_kj];
                }
            }
        }
    }

    template<typename T, std::size_t Rows, std::size_t Cols>
    T pseudo_det(const std::array<T, Rows*Cols> &in)
    {
        using std::sqrt;
        std::array<T, Cols * Cols> A;
        mat_T_mat_mul<T, Rows, Cols>(in, A);
        return sqrt(det(A));
    }

    template<typename T, std::size_t Rows, std::size_t Cols>
    bool pseudo_invert(const std::array<T, Rows*Cols> &in, std::array<T, Cols*Rows> &out)
    {
        std::array<T, Cols * Cols> A, A_inv;
        mat_T_mat_mul<T, Rows, Cols>(in, A);

        if(!invert(A, A_inv)) {
            return false;
        }

        mat_mat_T_mul<T, Cols, Cols, Rows>(A_inv, in, out);
        return true;
    }

    template<typename T, std::size_t Rows, std::size_t Cols>
    class PseudoInvert {
    public:
        bool apply(const std::array<T, Rows*Cols> &in, std::array<T, Cols*Rows> &out)
        {
            mat_T_mat_mul<T, Rows, Cols>(in, A);

            if(!invert(A, A_inv)) {
                return false;
            }

            mat_mat_T_mul<T, Cols, Cols, Rows>(A_inv, in, out);
            return true;
        }

    private:
        std::array<T, Cols * Cols> A, A_inv;
    };

    template<typename T, std::size_t N>
    class PseudoInvert<T, N, N> {
    public:
        static bool apply(const std::array<T, N*N> &in, std::array<T, N*N> &out)
        {
            return invert(in, out);
        }
    };

    template<typename T, int Rows, int Cols>
    class Matrix {
    public:
        static_assert(Rows > 0, "matrix row size must be positive");
        static_assert(Cols > 0, "matrix col size must be positive");

        Matrix() {}

        Matrix(std::initializer_list<T> values)
        {
            assert(values.size() == Rows*Cols);
            std::copy(std::begin(values), std::end(values), std::begin(this->values));
        }

        inline constexpr static int rows() { return Rows; }
        inline constexpr static int cols() { return Cols; }

        inline T sum() const
        {
          T ret = 0.0;
          for(const auto &v : values) {
            ret += v;
          }

          return ret;
        }

        inline void sum_cols(Vector<T, Rows> &v) const
        {
            get_col(0, v);

            for(int i = 0; i < Rows; ++i) {
                for(int j = 1; j < Cols; ++j) {
                    v[i] += (*this)(i, j);
                }
            }
        }

        inline T &operator()(const int i, const int j)
        {
            assert(i < Rows);
            assert(j < Cols);
            return values[i*cols() + j];
        }

        inline const T &operator()(const int i, const int j) const
        {
            assert(i < Rows);
            assert(j < Cols);
            return values[i*cols() + j];
        }

        inline void col(const int c, const Vector<T, Rows> &v)
        {
            assert(c < Cols);

            for(int d = 0; d < Rows; ++d) {
                (*this)(d, c) = v(d);
            }
        }

        inline void get_col(const int c, Vector<T, Rows> &v) const
        {
            assert(c < Cols);

            for(int d = 0; d < Rows; ++d) {
                v[d] = (*this)(d, c);
            }
        }

        inline void zero()
        {
            std::fill(begin(values), end(values), 0.);
        }

        inline void identity()
        {
            zero();
            auto N = StaticMin<Rows, Cols>::value;
            for(int i = 0; i < N; ++i) {
              (*this)(i, i) = 1.0;
          }
      }

        void describe(std::ostream &os) const
        {
            for(int i = 0; i < Rows; ++i) {
                for(int j = 0; j < Cols; ++j) {
                    os << (*this)(i, j) << " ";
                }
                os << "\n";
            }

            os << "\n";
        }

        friend std::ostream &operator<<(std::ostream &os, const Matrix &m)
        {
            m.describe(os);
            return os;
        }

        template<int OtherCols>
        inline Matrix<T, Rows, OtherCols> operator * (const Matrix<T, Cols, OtherCols> &other) const
        {
            Matrix<T, Rows, OtherCols> ret;
            ret.zero();

            for(int i = 0; i < Rows; ++i) {
                for(int j = 0; j < Cols; ++j) {
                    for(int k = 0; k < OtherCols; ++k) {
                        ret(i, k) += (*this)(i, j) * other(j, k);
                    }
                }
            }

            return ret;
        }

        inline bool inverse(Matrix<T, Cols, Rows> &result) const
        {
            PseudoInvert<T, Rows, Cols> p_inv;
            return p_inv.apply(values, result.values);
        }

        inline void mult(const Vector<T, Cols> &in, Vector<T, Rows> &out)
        {
            mat_vec_mul<T, Rows, Cols>(values, in, out);
        }

        inline void transpose_mult(const Vector<T, Rows> &in, Vector<T, Cols> &out)
        {
            mat_T_vec_mul<T, Rows, Cols>(values, in, out);
        }

        std::array<T, Rows * Cols> values;
    };

    template<typename T, int N>
    T measure(const Matrix<T, N, N> &mat)
    {
        static_assert(N > 0, "matrix size must be positive");
        return det(mat.values);
    }

    template<typename T, int Rows, int Cols>
    T measure(const Matrix<T, Rows, Cols> &mat)
    {
        static_assert(Rows > 0, "matrix row size must be positive");
        static_assert(Cols > 0, "matrix col size must be positive");

        return pseudo_det<T, Rows, Cols>(mat.values);
    }

    template<typename T>
    class Matrix<T, -1, -1> {
    public:

        Matrix() : rows_(0), cols_(0) {}

        Matrix(std::initializer_list<T> values)
        : rows_(0), cols_(0), values(values.size())
        {
            std::copy(std::begin(values), std::end(values), std::begin(this->values));
        }

        inline void set_rows(const int rows) {
            rows_ = rows;
        }

        inline void set_cols(const int cols) {
            cols_ = cols;
        }

        inline int rows() const { return rows_; }
        inline int cols() const { return cols_; }
        inline void resize(const int rows, const int cols)
        {
            set_rows(rows);
            set_cols(cols);
            values.resize(rows * cols);
        }

        inline T sum() const
        {
          T ret = 0.0;
          for(const auto &v : values) {
            ret += v;
          }

          return ret;
        }

        inline T &operator()(const int i, const int j)
        {
            assert(i < rows());
            assert(j < cols());
            return values[i*cols() + j];
        }

        inline const T &operator()(const int i, const int j) const
        {
            assert(i < rows());
            assert(j < cols());
            return values[i*cols() + j];
        }

        template<int Rows>
        inline void col(const int c, const Vector<T, Rows> &v)
        {
            assert(Rows == rows());
            assert(c < cols());

            for(int d = 0; d < rows(); ++d) {
                (*this)(d, c) = v(d);
            }
        }

        inline void zero()
        {
            std::fill(values.begin(), values.end(), 0.);
        }

        inline void identity()
        {
            assert(rows_ > 0);
            assert(cols_ > 0);

            zero();
            auto N = std::min(rows(), cols());
            for(int i = 0; i < N; ++i) {
              (*this)(i, i) = 1.0;
          }
      }

        void describe(std::ostream &os) const
        {
            for(int i = 0; i < rows(); ++i) {
                for(int j = 0; j < cols(); ++j) {
                    os << (*this)(i, j) << " ";
                }
                os << "\n";
            }

            os << "\n";
        }

        friend std::ostream &operator<<(std::ostream &os, const Matrix &m)
        {
            m.describe(os);
            return os;
        }

        template<class OtherMatrix>
        inline Matrix operator * (const OtherMatrix &other) const
        {
            assert(cols() == other.rows());

            Matrix ret;
            ret.set_size(rows(), other.cols());

            ret.zero();

            for(int i = 0; i < rows(); ++i) {
                for(int j = 0; j < cols(); ++j) {
                    for(int k = 0; k < other.cols(); ++k) {
                        ret(i, k) += (*this)(i, j) * other(j, k);
                    }
                }
            }

            return ret;
        }

        template<class OtherMatrix>
        inline Matrix &operator=(const OtherMatrix &other)
        {
              resize(other.rows(), other.cols());
              std::copy(other.values.begin(), other.values.end(), this->values.begin());
              return *this;
        }

        inline bool inverse(Matrix &result) const
        {
            // PseudoInvert<T, -1, -1> p_inv;
            // return p_inv.apply(*this, result);

            assert(false && "implement me");
            return false;
        }

        template<int Rows, int Cols>
        inline void mult(const Vector<T, Cols> &in, Vector<T, Rows> &out)
        {   
            assert(out.size() == rows());
            assert(in.size()  == cols());

            assert(false && "implement me");
            // mat_vec_mul<T, Rows, Cols>(values, in, out);
        }

        template<int Rows, int Cols>
        inline void transpose_mult(const Vector<T, Rows> &in, Vector<T, Cols> &out)
        {
            assert(false && "implement me");
            // mat_T_vec_mul<T, Rows, Cols>(values, in, out);
        }

        int rows_;
        int cols_;
        Storage<T> values;
    };

    template<typename T, int Rows, int Cols>
    class Resize< Matrix<T, Rows, Cols> > {
    public:
        void static apply(const Matrix<T, Rows, Cols> &, const int rows, const int cols)
        {
            assert(rows == Rows);
            assert(cols == Cols);
        }
    };

    template<typename T>
    class Resize< Matrix<T, -1, -1> > {
    public:
        void static apply(Matrix<T, -1, -1> &mat, const int rows, const int cols)
        {
            mat.resize(rows, cols);
        }
    };

    template<typename T, int N>
    void make_transpose(Matrix<T, N, N> &mat)
    {
        using std::swap;
        for(int i = 0; i < N; ++i) {
            for(int j = i + 1; j < N; ++j) {
                swap(mat(i, j), mat(j, i));
            }
        }
    }

    template<typename T>
    void make_transpose(Matrix<T, -1, -1> &mat)
    {
        assert(mat.rows() == mat.cols());
        using std::swap;
        for(int i = 0; i < mat.rows(); ++i) {
            for(int j = i + 1; j < mat.cols(); ++j) {
                swap(mat(i, j), mat(j, i));
            }
        }
    }

    template<typename T, int N>
    bool approxeq(const Matrix<T, N, N> &l, const Matrix<T, N, N> &r, const T tol = 1e-16)
    {
        using std::swap;
        for(int i = 0; i < N; ++i) {
            for(int j = 0; j < N; ++j) {
                if(!approxeq(l(i, j), r(i, j), tol)) {
                  return false;
                }
            }
        }

        return true;
    }

    // template<typename T>
    // class PseudoInvert<T, -1, -1> {
    // public:
    //     template<class MatIn, class MatOut>
    //     bool apply(const MatIn &in, MatOut &out)
    //     {
    //         // mat_T_mat_mul<T, Rows, Cols>(in, A);

    //         // if(!invert(A, A_inv)) {
    //         //     return false;
    //         // }

    //         // mat_mat_T_mul<T, Cols, Cols, Rows>(A_inv, in, out);
    //         // return true;

    //         assert(false && "implement me");
    //         return false;
    //     }

    // private:
    //     std::array<T, Cols * Cols> A, A_inv;
    // };
    
}

#endif //MOONOLITH_MATRIX_HPP
