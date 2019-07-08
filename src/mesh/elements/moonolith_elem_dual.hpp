#ifndef MOONOLITH_BIORTHOGONAL_ELEMENT_HPP
#define MOONOLITH_BIORTHOGONAL_ELEMENT_HPP

#include "moonolith_matrix.hpp"
#include "moonolith_elem.hpp"
#include "moonolith_elem_segment.hpp"
#include "moonolith_elem_triangle.hpp"
#include "moonolith_elem_quad.hpp"
#include "moonolith_elem_tetrahedron.hpp"
#include "moonolith_elem_hexahedron.hpp"

#include "moonolith_fe.hpp"

namespace moonolith {

    template<class Elem>
    class DualWeights {};

    template<typename T, int CoDim>
    class DualWeights<Segment<T, 1, CoDim>> {
    public:
        inline static void weights(Matrix<T, 2, 2> &mat)
        {
            mat.values[0] = 2.0;
            mat.values[1] = -1.0;
            mat.values[2] = -1.0;
            mat.values[3] = 2.0;
        }

        inline static void basis_transformation(Matrix<T, 2, 2> &mat)
        {
           mat.identity();
        }

        inline static void weights(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 2, 2> mat_buff;
            weights(mat_buff);
            mat = mat_buff;
        }

        inline static void basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 2, 2> mat_buff;
            basis_transformation(mat_buff);
            mat = mat_buff;
        }

        template<class MatrixT>
        inline static void inverse_basis_transformation(MatrixT &mat)
        {
           basis_transformation(mat);
        }
    };

    template<typename T, int CoDim>
    class DualWeights<Segment<T, 2, CoDim>> {
    public:
        inline static void weights(Matrix<T, 3, 3> &mat)
        {
            mat.values[0] = 2.7;
            mat.values[1] = 0.9;
            mat.values[2] = -0.45;

            mat.values[3] = 0.9;
            mat.values[4] = 2.7;
            mat.values[5] = -0.45;

            mat.values[6] = -2.6;
            mat.values[7] = -2.6;
            mat.values[8] = 1.9;
        }

        inline static void basis_transformation(Matrix<T, 3, 3> &mat)
        {
            basis_transformation(1./5., mat);
        }

        inline static void basis_transformation(const T alpha, Matrix<T, 3, 3> &mat)
        {
           mat.zero();
           mat.values[0] = 1;
           mat.values[4] = 1;
           mat.values[2] = alpha;
           mat.values[5] = alpha;
           mat.values[8] = (1 - 2*alpha);
        }

        inline static void weights(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 3, 3> mat_buff;
            weights(mat_buff);
            mat = mat_buff;
        }

        inline static void basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 3, 3> mat_buff;
            basis_transformation(mat_buff);
            mat = mat_buff;
        }

        inline static void inverse_basis_transformation(const T alpha, Matrix<T, 3, 3> &mat)
        {
           mat.zero();
           mat.values[0] = 1;
           mat.values[4] = 1;
           mat.values[2] = alpha/(1.0 - 2.0 * alpha);
           mat.values[5] = alpha/(1.0 - 2.0 * alpha);
           mat.values[8] = 1./(1 - 2*alpha);
        }

        inline static void inverse_basis_transformation(Matrix<T, 3, 3> &mat)
        {
            inverse_basis_transformation(1./5., mat);
        }

        inline static void inverse_basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 3, 3> mat_buff;
            inverse_basis_transformation(mat_buff);
            mat = mat_buff;
        }
    };

    template<typename T, int CoDim>
    class DualWeights<Triangle<T, 1, CoDim>> {
    public:
        inline static void weights(Matrix<T, 3, 3> &mat)
        {
            mat.values[0] =  3.0;
            mat.values[1] = -1.0;
            mat.values[2] = -1.0;

            mat.values[3] = -1.0;
            mat.values[4] =  3.0;
            mat.values[5] = -1.0;

            mat.values[6] = -1.0;
            mat.values[7] = -1.0;
            mat.values[8] =  3.0;
        }

        inline static void basis_transformation(Matrix<T, 3, 3> &mat)
        {
           mat.identity();
        }

        inline static void weights(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 3, 3> mat_buff;
            weights(mat_buff);
            mat = mat_buff;
        }

        inline static void basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 3, 3> mat_buff;
            basis_transformation(mat_buff);
            mat = mat_buff;
        }

        template<class MatrixT>
        inline static void inverse_basis_transformation(MatrixT &mat)
        {
            basis_transformation(mat);
        }
    };

    template<typename T, int CoDim>
    class DualWeights<Triangle<T, 2, CoDim>> {
    public:
        ///@brief mat = W * T(alpha), where W is the coefficients computed on the transformed basis with alpha = 1/5 
        inline static void weights(Matrix<T, 6, 6> &mat)
        {
            //hard-coded alpha 1./5.
            mat.values = {
                4.8, 0.8, 0.8, -0.2, 0.8, -0.2, 
                0.8, 4.8, 0.8, -0.2, -0.2, 0.8, 
                0.8, 0.8, 4.8, 0.8, -0.2, -0.2, 
                -3.3, -3.3, 1.2, 3.45, -1.425, -1.425, 
                1.2, -3.3, -3.3, -1.425, 3.45, -1.425, 
                -3.3, 1.2, -3.3, -1.425, -1.425, 3.45
            };
        }

        inline static void basis_transformation(Matrix<T, 6, 6> &mat)
        {
            basis_transformation(1./5., mat);
        }

        inline static void basis_transformation(const T alpha, Matrix<T, 6, 6> &mat)
        {
            mat.zero();

            mat.values[0] = 1;
            mat.values[3] = alpha;
            mat.values[5] = alpha;

            mat.values[7]  = 1;
            mat.values[9]  = alpha;
            mat.values[10] = alpha;

            mat.values[14] = 1;
            mat.values[16] = alpha;
            mat.values[17] = alpha;

            mat.values[21] = (1 - 2*alpha);
            mat.values[28] = (1 - 2*alpha);
            mat.values[35] = (1 - 2*alpha);

            // make_transpose(mat);
        }

        inline static void weights(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 6, 6> mat_buff;
            weights(mat_buff);
            mat = mat_buff;
        }

        inline static void basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 6, 6> mat_buff;
            basis_transformation(mat_buff);
            mat = mat_buff;
        }

        inline static void inverse_basis_transformation(const T alpha, Matrix<T, 6, 6> &mat)
        {
            mat.zero();

            mat.values[0] = 1;
            mat.values[3] = (1 - 2*alpha);
            mat.values[5] = (1 - 2*alpha);

            mat.values[7]  = 1;
            mat.values[9]  = (1 - 2*alpha);
            mat.values[10] = (1 - 2*alpha);

            mat.values[14] = 1;
            mat.values[16] = (1 - 2*alpha);
            mat.values[17] = (1 - 2*alpha);

            mat.values[21] = 1. / (1 - 2*alpha);
            mat.values[28] = 1. / (1 - 2*alpha);
            mat.values[35] = 1. / (1 - 2*alpha);
        }

        inline static void inverse_basis_transformation(Matrix<T, 6, 6> &mat)
        {
            inverse_basis_transformation(1./5., mat);
        }

        inline static void inverse_basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 6, 6> mat_buff;
            inverse_basis_transformation(mat_buff);
            mat = mat_buff;
        }
    };

    template<typename T, int CoDim>
    class DualWeights<Quad<T, 1, CoDim>> {
    public:
        inline static void weights(Matrix<T, 4, 4> &mat)
        {
            mat.values[0] =  4.0;
            mat.values[1] = -2.0;
            mat.values[2] =  1.0;
            mat.values[3] = -2.0;

            mat.values[4] = -2.0;
            mat.values[5] =  4.0;
            mat.values[6] = -2.0;
            mat.values[7] =  1.0;

            mat.values[8]  =  1.0;
            mat.values[9]  = -2.0;
            mat.values[10] =  4.0;
            mat.values[11] = -2.0;

            mat.values[12] = -2.0;
            mat.values[13] =  1.0;
            mat.values[14] = -2.0;
            mat.values[15] =  4.0;

            // make_transpose(mat);
        }

        inline static void basis_transformation(Matrix<T, 4, 4> &mat)
        {
            mat.identity();
        }


        inline static void weights(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 4, 4> mat_buff;
            weights(mat_buff);
            mat = mat_buff;
        }

        inline static void basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 4, 4> mat_buff;
            basis_transformation(mat_buff);
            mat = mat_buff;
        }

        template<class MatrixT>
        inline static void inverse_basis_transformation(MatrixT &mat)
        {
           basis_transformation(mat);
        }
    };

    template<typename T, int CoDim>
    class DualWeights<Quad<T, 2, CoDim>> {
    public:

        ///@brief mat = W * T(alpha), where W is the coefficients computed on the transformed basis with alpha = 1/5 
        inline static void weights(Matrix<T, 8, 8> &mat)
        {
            mat.values = {
                2.8,      0.1,     -0.8,      0.1,    -0.05,      0.4,      0.4,    -0.05, 
                0.1,      2.8,      0.1,     -0.8,    -0.05,    -0.05,      0.4,      0.4, 
                -0.8,      0.1,      2.8,      0.1,      0.4,    -0.05,    -0.05,      0.4, 
                0.1,     -0.8,      0.1,      2.8,      0.4,      0.4,    -0.05,    -0.05, 
                -4.2,     -4.2,      3.6,      3.6,      4.8,     -1.8,     -0.9,     -1.8, 
                3.6,     -4.2,     -4.2,      3.6,     -1.8,      4.8,     -1.8,     -0.9, 
                3.6,      3.6,     -4.2,     -4.2,     -0.9,     -1.8,      4.8,     -1.8, 
                -4.2,      3.6,      3.6,     -4.2,     -1.8,     -0.9,     -1.8,      4.8
             };
        }

        inline static void basis_transformation(Matrix<T, 8, 8> &mat)
        {
            basis_transformation(1./5, mat);
        }

        inline static void basis_transformation(const T alpha, Matrix<T, 8, 8> &mat)
        {
            mat.zero();

            mat.values[0] = 1;
            mat.values[4] = alpha;
            mat.values[7] = alpha;

            mat.values[9] = 1;
            mat.values[12] = alpha;
            mat.values[13] = alpha;

            mat.values[18] = 1;
            mat.values[21] = alpha;
            mat.values[22] = alpha;

            mat.values[27] = 1;
            mat.values[30] = alpha;
            mat.values[31] = alpha;

            mat.values[36] = (1 - 2*alpha);
            mat.values[45] = (1 - 2*alpha);
            mat.values[54] = (1 - 2*alpha);
            mat.values[63] = (1 - 2*alpha);

            // make_transpose(mat);
        }

        inline static void weights(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 8, 8> mat_buff;
            weights(mat_buff);
            mat = mat_buff;
        }

        inline static void basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 8, 8> mat_buff;
            basis_transformation(mat_buff);
            mat = mat_buff;
        }

        inline static void inverse_basis_transformation(const T alpha, Matrix<T, 8, 8> &mat)
        {
           mat.zero();
           
           mat.values[0] = 1;
           mat.values[4] = (1 - 2 * alpha);
           mat.values[7] = (1 - 2 * alpha);

           mat.values[9] = 1;
           mat.values[12] = (1 - 2 * alpha);
           mat.values[13] = (1 - 2 * alpha);

           mat.values[18] = 1;
           mat.values[21] = (1 - 2 * alpha);
           mat.values[22] = (1 - 2 * alpha);

           mat.values[27] = 1;
           mat.values[30] = (1 - 2 * alpha);
           mat.values[31] = (1 - 2 * alpha);

           mat.values[36] = 1. / (1 - 2*alpha);
           mat.values[45] = 1. / (1 - 2*alpha);
           mat.values[54] = 1. / (1 - 2*alpha);
           mat.values[63] = 1. / (1 - 2*alpha);
        }

        inline static void inverse_basis_transformation(Matrix<T, 8, 8> &mat)
        {
            inverse_basis_transformation(1./5., mat);
        }

        inline static void inverse_basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 8, 8> mat_buff;
            inverse_basis_transformation(mat_buff);
            mat = mat_buff;
        }
    };

    template<typename T, int CoDim>
    class DualWeights<Tetrahedron<T, 1, CoDim>> {
    public:
        inline static void weights(Matrix<T, 4, 4> &mat)
        {
            mat.values[0] =  4.0;
            mat.values[1] = -1.0;
            mat.values[2] = -1.0;
            mat.values[3] = -1.0;

            mat.values[4] = -1.0;
            mat.values[5] =  4.0;
            mat.values[6] = -1.0;
            mat.values[7] = -1.0;

            mat.values[8]  = -1.0;
            mat.values[9]  = -1.0;
            mat.values[10] =  4.0;
            mat.values[11] = -1.0;

            mat.values[12] = -1.0;
            mat.values[13] = -1.0;
            mat.values[14] = -1.0;
            mat.values[15] =  4.0;
        }

        inline static void basis_transformation(Matrix<T, 4, 4> &mat)
        {
           mat.identity();
        }

        inline static void weights(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 4, 4> mat_buff;
            weights(mat_buff);
            mat = mat_buff;
        }

        inline static void basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 4, 4> mat_buff;
            basis_transformation(mat_buff);
            mat = mat_buff;
        }

        template<class MatrixT>
        inline static void inverse_basis_transformation(MatrixT &mat)
        {
           basis_transformation(mat);
        }
    };

    template<typename T>
    class ConstantElemDualWeights {
    public:
        inline static void weights(Matrix<T, 1, 1> &mat)
        {
           mat.values[0] = 1.0;
        }

        inline static void basis_transformation(Matrix<T, 1, 1> &mat)
        {
            mat.values[0] = 1.0;
        }

        inline static void weights(Matrix<T, -1, -1> &mat)
        {
           mat.resize(1, 1);
           mat.values[0] = 1.0;
        }

        inline static void basis_transformation(Matrix<T, -1, -1> &mat)
        {
            mat.resize(1, 1);
            mat.values[0] = 1.0;
        }

        template<class MatrixT>
        inline static void inverse_basis_transformation(MatrixT &mat)
        {
           basis_transformation(mat);
        }
    };

    template<typename T, int CoDim>
    class DualWeights<Hexahedron<T, 0, CoDim>> : public ConstantElemDualWeights<T> {};
    
    template<typename T, int CoDim>
    class DualWeights<Tetrahedron<T, 0, CoDim>> : public ConstantElemDualWeights<T> {};

    template<typename T, int CoDim>
    class DualWeights<Quad<T, 0, CoDim>> : public ConstantElemDualWeights<T> {};

    template<typename T, int CoDim>
    class DualWeights<Triangle<T, 0, CoDim>> : public ConstantElemDualWeights<T> {};

    template<typename T, int CoDim>
    class DualWeights<Segment<T, 0, CoDim>> : public ConstantElemDualWeights<T> {};

    template<typename T, int CoDim>
    class DualWeights<Hexahedron<T, 1, CoDim>> {
    public:
        inline static void weights(Matrix<T, 8, 8> &mat)
        {
            mat.values = {
                8.0, -4.0, 2.0, -4.0, -4.0, 2.0, -1.0, 2.0, 
                -4.0, 8.0, -4.0, 2.0, 2.0, -4.0, 2.0, -1.0, 
                2.0, -4.0, 8.0, -4.0, -1.0, 2.0, -4.0, 2.0, 
                -4.0, 2.0, -4.0, 8.0, 2.0, -1.0, 2.0, -4.0, 
                -4.0, 2.0, -1.0, 2.0, 8.0, -4.0, 2.0, -4.0, 
                2.0, -4.0, 2.0, -1.0, -4.0, 8.0, -4.0, 2.0, 
                -1.0, 2.0, -4.0, 2.0, 2.0, -4.0, 8.0, -4.0, 
                2.0, -1.0, 2.0, -4.0, -4.0, 2.0, -4.0, 8.0
            };
        }

        inline static void basis_transformation(Matrix<T, 8, 8> &mat)
        {
           mat.identity();
        }


        inline static void weights(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 8, 8> mat_buff;
            weights(mat_buff);
            mat = mat_buff;
        }

        inline static void basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 8, 8> mat_buff;
            basis_transformation(mat_buff);
            mat = mat_buff;
        }

        template<class MatrixT>
        inline static void inverse_basis_transformation(MatrixT &mat)
        {
           basis_transformation(mat);
        }
    };


    template<typename T, int CoDim>
    class DualWeights<Hexahedron<T, 2, CoDim>> {
    public:
        inline static void weights(Matrix<T, 27, 27> &mat)
        {
            mat.values = {
                0.629738, 0.209913, 0.0699708, 0.209913, 0.209913, 0.0699708, 0.0233236, 0.0699708, -0.104956, -0.0349854, -0.0349854, -0.104956, -0.104956, -0.0349854, -0.0116618, -0.0349854, -0.0349854, -0.0116618, -0.0116618, -0.0349854, 0.0174927, 0.0174927, 0.0058309, 0.0058309, 0.0174927, 0.0058309, -0.00291545, 
                0.209913, 0.629738, 0.209913, 0.0699708, 0.0699708, 0.209913, 0.0699708, 0.0233236, -0.104956, -0.104956, -0.0349854, -0.0349854, -0.0349854, -0.104956, -0.0349854, -0.0116618, -0.0349854, -0.0349854, -0.0116618, -0.0116618, 0.0174927, 0.0174927, 0.0174927, 0.0058309, 0.0058309, 0.0058309, -0.00291545, 
                0.0699708, 0.209913, 0.629738, 0.209913, 0.0233236, 0.0699708, 0.209913, 0.0699708, -0.0349854, -0.104956, -0.104956, -0.0349854, -0.0116618, -0.0349854, -0.104956, -0.0349854, -0.0116618, -0.0349854, -0.0349854, -0.0116618, 0.0174927, 0.0058309, 0.0174927, 0.0174927, 0.0058309, 0.0058309, -0.00291545, 
                0.209913, 0.0699708, 0.209913, 0.629738, 0.0699708, 0.0233236, 0.0699708, 0.209913, -0.0349854, -0.0349854, -0.104956, -0.104956, -0.0349854, -0.0116618, -0.0349854, -0.104956, -0.0116618, -0.0116618, -0.0349854, -0.0349854, 0.0174927, 0.0058309, 0.0058309, 0.0174927, 0.0174927, 0.0058309, -0.00291545, 
                0.209913, 0.0699708, 0.0233236, 0.0699708, 0.629738, 0.209913, 0.0699708, 0.209913, -0.0349854, -0.0116618, -0.0116618, -0.0349854, -0.104956, -0.0349854, -0.0116618, -0.0349854, -0.104956, -0.0349854, -0.0349854, -0.104956, 0.0058309, 0.0174927, 0.0058309, 0.0058309, 0.0174927, 0.0174927, -0.00291545, 
                0.0699708, 0.209913, 0.0699708, 0.0233236, 0.209913, 0.629738, 0.209913, 0.0699708, -0.0349854, -0.0349854, -0.0116618, -0.0116618, -0.0349854, -0.104956, -0.0349854, -0.0116618, -0.104956, -0.104956, -0.0349854, -0.0349854, 0.0058309, 0.0174927, 0.0174927, 0.0058309, 0.0058309, 0.0174927, -0.00291545, 
                0.0233236, 0.0699708, 0.209913, 0.0699708, 0.0699708, 0.209913, 0.629738, 0.209913, -0.0116618, -0.0349854, -0.0349854, -0.0116618, -0.0116618, -0.0349854, -0.104956, -0.0349854, -0.0349854, -0.104956, -0.104956, -0.0349854, 0.0058309, 0.0058309, 0.0174927, 0.0174927, 0.0058309, 0.0174927, -0.00291545, 
                0.0699708, 0.0233236, 0.0699708, 0.209913, 0.209913, 0.0699708, 0.209913, 0.629738, -0.0116618, -0.0116618, -0.0349854, -0.0349854, -0.0349854, -0.0116618, -0.0349854, -0.104956, -0.0349854, -0.0349854, -0.104956, -0.104956, 0.0058309, 0.0058309, 0.0058309, 0.0174927, 0.0174927, 0.0174927, -0.00291545, 
                1.46939, 1.46939, 0.489796, 0.489796, 0.489796, 0.489796, 0.163265, 0.163265, -2.20408, -0.244898, -0.734694, -0.244898, -0.244898, -0.244898, -0.0816327, -0.0816327, -0.734694, -0.0816327, -0.244898, -0.0816327, 0.367347, 0.367347, 0.0408163, 0.122449, 0.0408163, 0.122449, -0.0612245, 
                0.489796, 1.46939, 1.46939, 0.489796, 0.163265, 0.489796, 0.489796, 0.163265, -0.244898, -2.20408, -0.244898, -0.734694, -0.0816327, -0.244898, -0.244898, -0.0816327, -0.0816327, -0.734694, -0.0816327, -0.244898, 0.367347, 0.0408163, 0.367347, 0.0408163, 0.122449, 0.122449, -0.0612245, 
                0.489796, 0.489796, 1.46939, 1.46939, 0.163265, 0.163265, 0.489796, 0.489796, -0.734694, -0.244898, -2.20408, -0.244898, -0.0816327, -0.0816327, -0.244898, -0.244898, -0.244898, -0.0816327, -0.734694, -0.0816327, 0.367347, 0.122449, 0.0408163, 0.367347, 0.0408163, 0.122449, -0.0612245, 
                1.46939, 0.489796, 0.489796, 1.46939, 0.489796, 0.163265, 0.163265, 0.489796, -0.244898, -0.734694, -0.244898, -2.20408, -0.244898, -0.0816327, -0.0816327, -0.244898, -0.0816327, -0.244898, -0.0816327, -0.734694, 0.367347, 0.0408163, 0.122449, 0.0408163, 0.367347, 0.122449, -0.0612245, 
                1.46939, 0.489796, 0.163265, 0.489796, 1.46939, 0.489796, 0.163265, 0.489796, -0.244898, -0.0816327, -0.0816327, -0.244898, -2.20408, -0.734694, -0.244898, -0.734694, -0.244898, -0.0816327, -0.0816327, -0.244898, 0.0408163, 0.367347, 0.122449, 0.122449, 0.367347, 0.0408163, -0.0612245, 
                0.489796, 1.46939, 0.489796, 0.163265, 0.489796, 1.46939, 0.489796, 0.163265, -0.244898, -0.244898, -0.0816327, -0.0816327, -0.734694, -2.20408, -0.734694, -0.244898, -0.244898, -0.244898, -0.0816327, -0.0816327, 0.0408163, 0.367347, 0.367347, 0.122449, 0.122449, 0.0408163, -0.0612245, 
                0.163265, 0.489796, 1.46939, 0.489796, 0.163265, 0.489796, 1.46939, 0.489796, -0.0816327, -0.244898, -0.244898, -0.0816327, -0.244898, -0.734694, -2.20408, -0.734694, -0.0816327, -0.244898, -0.244898, -0.0816327, 0.0408163, 0.122449, 0.367347, 0.367347, 0.122449, 0.0408163, -0.0612245, 
                0.489796, 0.163265, 0.489796, 1.46939, 0.489796, 0.163265, 0.489796, 1.46939, -0.0816327, -0.0816327, -0.244898, -0.244898, -0.734694, -0.244898, -0.734694, -2.20408, -0.0816327, -0.0816327, -0.244898, -0.244898, 0.0408163, 0.122449, 0.122449, 0.367347, 0.367347, 0.0408163, -0.0612245, 
                0.489796, 0.489796, 0.163265, 0.163265, 1.46939, 1.46939, 0.489796, 0.489796, -0.734694, -0.0816327, -0.244898, -0.0816327, -0.244898, -0.244898, -0.0816327, -0.0816327, -2.20408, -0.244898, -0.734694, -0.244898, 0.122449, 0.367347, 0.0408163, 0.122449, 0.0408163, 0.367347, -0.0612245, 
                0.163265, 0.489796, 0.489796, 0.163265, 0.489796, 1.46939, 1.46939, 0.489796, -0.0816327, -0.734694, -0.0816327, -0.244898, -0.0816327, -0.244898, -0.244898, -0.0816327, -0.244898, -2.20408, -0.244898, -0.734694, 0.122449, 0.0408163, 0.367347, 0.0408163, 0.122449, 0.367347, -0.0612245, 
                0.163265, 0.163265, 0.489796, 0.489796, 0.489796, 0.489796, 1.46939, 1.46939, -0.244898, -0.0816327, -0.734694, -0.0816327, -0.0816327, -0.0816327, -0.244898, -0.244898, -0.734694, -0.244898, -2.20408, -0.244898, 0.122449, 0.122449, 0.0408163, 0.367347, 0.0408163, 0.367347, -0.0612245, 
                0.489796, 0.163265, 0.163265, 0.489796, 1.46939, 0.489796, 0.489796, 1.46939, -0.0816327, -0.244898, -0.0816327, -0.734694, -0.244898, -0.0816327, -0.0816327, -0.244898, -0.244898, -0.734694, -0.244898, -2.20408, 0.122449, 0.0408163, 0.122449, 0.0408163, 0.367347, 0.367347, -0.0612245, 
                3.42857, 3.42857, 3.42857, 3.42857, 1.14286, 1.14286, 1.14286, 1.14286, -5.14286, -5.14286, -5.14286, -5.14286, -0.571429, -0.571429, -0.571429, -0.571429, -1.71429, -1.71429, -1.71429, -1.71429, 7.71429, 0.857143, 0.857143, 0.857143, 0.857143, 2.57143, -1.28571, 
                3.42857, 3.42857, 1.14286, 1.14286, 3.42857, 3.42857, 1.14286, 1.14286, -5.14286, -0.571429, -1.71429, -0.571429, -5.14286, -5.14286, -1.71429, -1.71429, -5.14286, -0.571429, -1.71429, -0.571429, 0.857143, 7.71429, 0.857143, 2.57143, 0.857143, 0.857143, -1.28571, 
                1.14286, 3.42857, 3.42857, 1.14286, 1.14286, 3.42857, 3.42857, 1.14286, -0.571429, -5.14286, -0.571429, -1.71429, -1.71429, -5.14286, -5.14286, -1.71429, -0.571429, -5.14286, -0.571429, -1.71429, 0.857143, 0.857143, 7.71429, 0.857143, 2.57143, 0.857143, -1.28571, 
                1.14286, 1.14286, 3.42857, 3.42857, 1.14286, 1.14286, 3.42857, 3.42857, -1.71429, -0.571429, -5.14286, -0.571429, -1.71429, -1.71429, -5.14286, -5.14286, -1.71429, -0.571429, -5.14286, -0.571429, 0.857143, 2.57143, 0.857143, 7.71429, 0.857143, 0.857143, -1.28571, 
                3.42857, 1.14286, 1.14286, 3.42857, 3.42857, 1.14286, 1.14286, 3.42857, -0.571429, -1.71429, -0.571429, -5.14286, -5.14286, -1.71429, -1.71429, -5.14286, -0.571429, -1.71429, -0.571429, -5.14286, 0.857143, 0.857143, 2.57143, 0.857143, 7.71429, 0.857143, -1.28571, 
                1.14286, 1.14286, 1.14286, 1.14286, 3.42857, 3.42857, 3.42857, 3.42857, -1.71429, -1.71429, -1.71429, -1.71429, -0.571429, -0.571429, -0.571429, -0.571429, -5.14286, -5.14286, -5.14286, -5.14286, 2.57143, 0.857143, 0.857143, 0.857143, 0.857143, 7.71429, -1.28571, 
                8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, -12.0, -12.0, -12.0, -12.0, -12.0, -12.0, -12.0, -12.0, -12.0, -12.0, -12.0, -12.0, 18.0, 18.0, 18.0, 18.0, 18.0, 18.0, -27
            };
        }

        inline static void basis_transformation(Matrix<T, 27, 27> &mat)
        {
           mat.identity();
        }

        inline static void weights(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 27, 27> mat_buff;
            weights(mat_buff);
            mat = mat_buff;
        }

        inline static void basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 27, 27> mat_buff;
            basis_transformation(mat_buff);
            mat = mat_buff;
        }

        template<class MatrixT>
        inline static void inverse_basis_transformation(MatrixT &mat)
        {
           basis_transformation(mat);
        }
    };

    template<typename T, int CoDim>
    class DualWeights<Tetrahedron<T, 2, CoDim>> {
    public:
        inline static void weights(Matrix<T, 10, 10> &mat)
        {
            mat.values = {
                7.0, 0.7, 0.7, 0.7, 0.175, 0.7, 0.175, 0.175, 0.7, 0.7, 
                0.7, 7.0, 0.7, 0.7, 0.175, 0.175, 0.7, 0.7, 0.175, 0.7, 
                0.7, 0.7, 7.0, 0.7, 0.7, 0.175, 0.175, 0.7, 0.7, 0.175, 
                0.7, 0.7, 0.7, 7.0, 0.7, 0.7, 0.7, 0.175, 0.175, 0.175, 
                -3.9, -3.9, 1.2, 1.2, 5.55, -1.875, -1.875, -1.875, -1.875, 1.2, 
                1.2, -3.9, -3.9, 1.2, -1.875, 5.55, -1.875, 1.2, -1.875, -1.875, 
                -3.9, 1.2, -3.9, 1.2, -1.875, -1.875, 5.55, -1.875, 1.2, -1.875, 
                -3.9, 1.2, 1.2, -3.9, -1.875, 1.2, -1.875, 5.55, -1.875, -1.875, 
                1.2, -3.9, 1.2, -3.9, -1.875, -1.875, 1.2, -1.875, 5.55, -1.875, 
                1.2, 1.2, -3.9, -3.9, 1.2, -1.875, -1.875, -1.875, -1.875, 5.55, 
            };
        }

        inline static void basis_transformation(Matrix<T, 10, 10> &mat)
        {
            mat.values = {
                1, 0, 0, 0, 0.2, 0, 0.2, 0.2, 0, 0, 
                0, 1, 0, 0, 0.2, 0.2, 0, 0, 0.2, 0, 
                0, 0, 1, 0, 0, 0.2, 0.2, 0, 0, 0.2, 
                0, 0, 0, 1, 0, 0, 0, 0.2, 0.2, 0.2, 
                0, 0, 0, 0, 0.6, 0, 0, 0, 0, 0, 
                0, 0, 0, 0, 0, 0.6, 0, 0, 0, 0, 
                0, 0, 0, 0, 0, 0, 0.6, 0, 0, 0, 
                0, 0, 0, 0, 0, 0, 0, 0.6, 0, 0, 
                0, 0, 0, 0, 0, 0, 0, 0, 0.6, 0, 
                0, 0, 0, 0, 0, 0, 0, 0, 0, 0.6
            };

            // make_transpose(mat);
        }

        inline static void weights(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 10, 10> mat_buff;
            weights(mat_buff);
            mat = mat_buff;
        }

        inline static void basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 10, 10> mat_buff;
            basis_transformation(mat_buff);
            mat = mat_buff;
        }

        inline static void inverse_basis_transformation(const T alpha, Matrix<T, 10, 10> &mat)
        {
           mat.zero();
           
           mat.values[0] = 1;
           mat.values[4] = (1 - 2*alpha);
           mat.values[6] = (1 - 2*alpha);
           mat.values[7] = (1 - 2*alpha);

           mat.values[11] = 1;
           mat.values[14] = (1 - 2*alpha);
           mat.values[15] = (1 - 2*alpha);
           mat.values[18] = (1 - 2*alpha);

           mat.values[22] = 1;
           mat.values[25] = (1 - 2*alpha);
           mat.values[26] = (1 - 2*alpha);
           mat.values[29] = (1 - 2*alpha);

           mat.values[33] = 1;
           mat.values[37] = (1 - 2*alpha);
           mat.values[38] = (1 - 2*alpha);
           mat.values[39] = (1 - 2*alpha);

           mat.values[44] = 1./(1 - 2*alpha);
           mat.values[55] = 1./(1 - 2*alpha);
           mat.values[66] = 1./(1 - 2*alpha);
           mat.values[77] = 1./(1 - 2*alpha);
           mat.values[88] = 1./(1 - 2*alpha);
           mat.values[99] = 1./(1 - 2*alpha);
        }

        inline static void inverse_basis_transformation(Matrix<T, 10, 10> &mat)
        {
            inverse_basis_transformation(1./5., mat);
        }

        inline static void inverse_basis_transformation(Matrix<T, -1, -1> &mat)
        {
            Matrix<T, 10, 10> mat_buff;
            inverse_basis_transformation(mat_buff);
            mat = mat_buff;
        }
    };

    template<typename T, int Dim, int CoDim>
    class DualWeights<Elem<T, Dim, CoDim>> {
    public:
        inline static void weights(Matrix<T, -1, -1> &mat)
        {
            assert(false && "It should never come here");
            mat.values = {};
        }

        inline static void basis_transformation(Matrix<T, -1, -1> &mat)
        {
            assert(false && "It should never come here");
            mat.values = {};
        }

        template<class MatrixT>
        inline static void inverse_basis_transformation(MatrixT &mat)
        {
            assert(false && "It should never come here");
            mat.values = {};
        }
    };

    template<class Elem>
    class DualWeightsWithType {
    public:
        inline static void weights(const FEType &, Matrix<typename Elem::T, Elem::NNodes, Elem::NNodes> &mat)
        {
            DualWeights<Elem>::weights(mat);
        }

        inline static void basis_transformation(const FEType &, Matrix<typename Elem::T, Elem::NNodes, Elem::NNodes> &mat)
        {
            DualWeights<Elem>::basis_transformation(mat);
        }

        inline static void inverse_basis_transformation(const FEType &, Matrix<typename Elem::T, Elem::NNodes, Elem::NNodes> &mat)
        {
            DualWeights<Elem>::inverse_basis_transformation(mat);
        }
    };

    template<typename T, int Dim, int CoDim>
    class DualWeightsWithType<Elem<T, Dim, CoDim>> {
    public:
        inline static void weights(const FEType &type, Matrix<T, -1, -1> &mat)
        {
            switch(type) {
                case EDGE1:
                {
                    DualWeights<Segment<T, 0, CoDim>>::weights(mat);
                    break;
                }
                case EDGE2:
                {
                    DualWeights<Segment<T, 1, CoDim>>::weights(mat);
                    break;
                }
                case EDGE3:
                {
                    DualWeights<Segment<T, 2, CoDim>>::weights(mat);
                    break;
                }
                case TRI1:
                {
                    DualWeights<Triangle<T, 0, CoDim>>::weights(mat);
                    break;
                }
                case TRI3:
                {
                    DualWeights<Triangle<T, 1, CoDim>>::weights(mat);
                    break;
                }
                case TRI6:
                {
                    DualWeights<Triangle<T, 2, CoDim>>::weights(mat);
                    break;
                }
                case QUAD4:
                {
                    DualWeights<Quad<T, 1, CoDim>>::weights(mat);
                    break;
                }
                case QUAD8:
                {
                    DualWeights<Quad<T, 2, CoDim>>::weights(mat);
                    break;
                }
                case TET4:
                {
                    DualWeights<Tetrahedron<T, 1, CoDim>>::weights(mat);
                    break;
                }
                case TET10:
                {
                    DualWeights<Tetrahedron<T, 2, CoDim>>::weights(mat);
                    break;
                }
                case HEX8:
                {
                    DualWeights<Hexahedron<T, 1, CoDim>>::weights(mat);
                    break;
                }
                case HEX27:
                {
                    assert(false && "implement me");
                    DualWeights<Hexahedron<T, 2, CoDim>>::weights(mat);
                    break;
                }
                case HEX1:
                {
                    DualWeights<Hexahedron<T, 0, CoDim>>::weights(mat);
                    break;
                }
                default:
                {
                    assert(false && "implement me");
                    break;
                }
            }
        }

        inline static void basis_transformation(const FEType &type, Matrix<T, -1, -1> &mat)
        {
            switch(type) {
                case EDGE1:
                {
                    DualWeights<Segment<T, 0, CoDim>>::basis_transformation(mat);
                    break;
                }
                case EDGE2:
                {
                    DualWeights<Segment<T, 1, CoDim>>::basis_transformation(mat);
                    break;
                }
                case EDGE3:
                {
                    DualWeights<Segment<T, 2, CoDim>>::basis_transformation(mat);
                    break;
                }
                case TRI1:
                {
                    DualWeights<Triangle<T, 0, CoDim>>::basis_transformation(mat);
                    break;
                }
                case TRI3:
                {
                    DualWeights<Triangle<T, 1, CoDim>>::basis_transformation(mat);
                    break;
                }
                case TRI6:
                {
                    DualWeights<Triangle<T, 2, CoDim>>::basis_transformation(mat);
                    break;
                }
                case QUAD1:
                {
                    DualWeights<Quad<T, 0, CoDim>>::basis_transformation(mat);
                    break;
                }
                case QUAD4:
                {
                    DualWeights<Quad<T, 1, CoDim>>::basis_transformation(mat);
                    break;
                }
                case QUAD8:
                {
                    DualWeights<Quad<T, 2, CoDim>>::basis_transformation(mat);
                    break;
                }
                case TET4:
                {
                    DualWeights<Tetrahedron<T, 1, CoDim>>::basis_transformation(mat);
                    break;
                }
                case TET10:
                {
                    DualWeights<Tetrahedron<T, 2, CoDim>>::basis_transformation(mat);
                    break;
                }
                case TET1:
                {
                    DualWeights<Tetrahedron<T, 0, CoDim>>::basis_transformation(mat);
                    break;
                }
                case HEX8:
                {
                    DualWeights<Hexahedron<T, 1, CoDim>>::basis_transformation(mat);
                    break;
                }
                case HEX27:
                {
                    assert(false && "implement me");
                    // DualWeights<Hexahedron<T, 2, CoDim>>::basis_transformation(mat);
                    break;
                }
                case HEX1:
                {
                    DualWeights<Hexahedron<T, 0, CoDim>>::basis_transformation(mat);
                    break;
                }
                default:
                {
                    assert(false && "implement me");
                    break;
                }
            }

        }

        ///////////////////////////////////////////////////////////////////////////

        inline static void inverse_basis_transformation(const FEType &type, Matrix<T, -1, -1> &mat)
        {
            switch(type) {
                case EDGE1:
                {
                    DualWeights<Segment<T, 0, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case EDGE2:
                {
                    DualWeights<Segment<T, 1, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case EDGE3:
                {
                    DualWeights<Segment<T, 2, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case TRI1:
                {
                    DualWeights<Triangle<T, 0, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case TRI3:
                {
                    DualWeights<Triangle<T, 1, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case TRI6:
                {
                    DualWeights<Triangle<T, 2, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case QUAD1:
                {
                    DualWeights<Quad<T, 0, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case QUAD4:
                {
                    DualWeights<Quad<T, 1, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case QUAD8:
                {
                    DualWeights<Quad<T, 2, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case TET4:
                {
                    DualWeights<Tetrahedron<T, 1, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case TET10:
                {
                    DualWeights<Tetrahedron<T, 2, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case TET1:
                {
                    DualWeights<Tetrahedron<T, 0, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case HEX8:
                {
                    DualWeights<Hexahedron<T, 1, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case HEX27:
                {
                    assert(false && "implement me");
                    // DualWeights<Hexahedron<T, 2, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                case HEX1:
                {
                    DualWeights<Hexahedron<T, 0, CoDim>>::inverse_basis_transformation(mat);
                    break;
                }
                default:
                {
                    assert(false && "implement me");
                    break;
                }
            }
        }
    };

    template<class Elem, bool NATIVE = true>
    class Dual final : public FEInterface<typename Elem::T, Elem::Dim, Elem::CoDim> {
    public:
        static const int Dim    = Elem::Dim;
        static const int CoDim  = Elem::CoDim;
        static const int NNodes = Elem::NNodes;

        using T        = typename Elem::T;
        using FE       = moonolith::FEInterface<T, Dim, CoDim>;        

        using Point    = typename Elem::Point;
        using Vector   = typename Elem::Vector;
        
        using CoPoint  = typename Elem::CoPoint;
        using CoVector = typename Elem::CoVector;

        template<typename E>
        using Array = typename StorageTraits<E, NNodes>::Type;

        Dual() : primal_(nullptr) /*, alpha_(alpha)*/ 
        {
            if(NNodes > 0) {
                init_weights();
            }
        }

        void init(FE &primal) {
            primal_ = &primal;
            init();
        }

        void reinit()
        {
            assert(primal_ && "init has to be called at least once");
            
            const uint n     = n_quad_points();
            const uint n_qp  = n_quad_points();
            const uint n_fun = n_shape_functions();

            if(has_fun()) {
                for(uint i = 0; i < n_fun; ++i) {
                    const auto offset_i = i * n_fun;

                    fun_[i].resize(n);

                    for(uint k = 0; k < n_qp; ++k) {
                        fun_[i][k] = 0.;

                        for(uint j = 0; j < n_fun; ++j) {
                            fun_[i][k] += w.values[offset_i + j] * primal_->fun(j, k);
                        }
                    }
                }
            }

            if(has_grad()) {    
                Vector g;

                for(uint i = 0; i < n_fun; ++i) {
                    const auto offset_i = i * n_fun;

                    grad_[i].resize(n_qp);

                    for(uint k = 0; k < n_qp; ++k) {
                        moonolith::fill(grad_[i][k], 0.);

                        for(uint j = 0; j < n_fun; ++j) {
                            primal_->grad(j, k, g);
                            grad_[i][k] += w.values[offset_i + j] * g;
                        }
                    }
                }
            }
        }

        inline T fun(const Integer i, const Integer qp) override
        {
            return fun_[i][qp];
        }

        inline void grad(const Integer i, const Integer qp, Vector &g) override
        {
            g = grad_[i][qp];
        }

        inline void jacobian(const Integer qp, Matrix<T, CoDim, Dim> &J) override
        {
            assert(primal_);
            primal_->jacobian(qp, J);
        }

        inline T dx(const Integer qp) override
        {   
            assert(primal_);
            return primal_->dx(qp);
        }

        inline uint n_shape_functions() const override { return fun_.size(); }

        inline uint n_quad_points() const override
        {
            assert(primal_);
            return primal_->n_quad_points();
        }

        inline bool has_fun() const override
        {
            assert(primal_);
            return primal_->has_fun();
        }

        inline bool has_grad() const override
        {
            assert(primal_);
            return primal_->has_grad();
        }

        inline bool has_jacobian() const override
        {
            assert(primal_);
            return primal_->has_jacobian();
        }

        inline FEType type() const override {
            assert(primal_);
            return primal_->type();
        }

    private:
        FE *primal_;
        // T alpha_;
        Matrix<T, NNodes, NNodes> w;
        Array<Storage<T>> fun_;
        Array<Storage<Vector>> grad_;

        void init_weights()
        {
            DualWeights<Elem>::weights(w);
        }

        void init_weights_with_type()
        {
            DualWeightsWithType<Elem>::weights(type(), w);
        }

        inline void set_sizes(const int n_funs)
        {
            Resize< Array<Storage<T>> >::apply(fun_, n_funs);
            Resize< Array<Storage<Vector>> >::apply(grad_, n_funs);
        }

        void init()
        {
            assert(primal_);
            set_sizes(primal_->n_shape_functions());

            if(NNodes <= 0) {
                init_weights_with_type();
            }

           reinit();
        }
    };

}

#endif //MOONOLITH_BIORTHOGONAL_ELEMENT_HPP
