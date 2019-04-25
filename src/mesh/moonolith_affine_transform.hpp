#ifndef MOONOLITH_AFFINE_TRANSFORM_HPP
#define MOONOLITH_AFFINE_TRANSFORM_HPP

#include "moonolith_expanding_array.hpp"
#include "moonolith_vector.hpp"
#include "moonolith_transform.hpp"

#include <array>

namespace moonolith {
	template<typename T, std::size_t Rows, std::size_t Cols>
	bool pseudo_invert(const std::array<T, Rows*Cols> &in, std::array<T, Cols*Rows> &out);


	template<typename T, int Dim, int CoDim = Dim>
	class AffineTransform final : public Transform<T, Dim, CoDim> {
	public:
		using Vector = moonolith::Vector<T, Dim>;
		using CoVector = moonolith::Vector<T, CoDim>;
		using Point = moonolith::Vector<T, Dim>;
		using CoPoint = moonolith::Vector<T, CoDim>;

		bool apply(const Point &in, CoPoint &out) override
		{
			for(int i = 0; i < CoDim; ++i) {
				const auto offset = i * Dim;
				out[i] = mat[offset] * in[0] + b[i];

				for(int j = 1; j < Dim; ++j) {
					out[i] += mat[offset + j] * in[j];
				}
			}

            return true;
		}

		/// @brief out = A^T in
		void apply_to_direction(const Vector &in, CoVector &out) const
		{
			for(int i = 0; i < CoDim; ++i) {
				out[i] = 0.;
			}

			for(int i = 0; i < Dim; ++i) {
				const auto offset = i * Dim;
				for(int j = 0; j < CoDim; ++j) {
					out[j] += mat_inv[offset + j] * in[i];
				}
			}
		}

		/// @brief out = A^-T in
		void apply_inverse_to_direction(const CoVector &in, Vector &out) const
		{
			for(int i = 0; i < Dim; ++i) {
				out[i] = 0.;
			}

			for(int i = 0; i < CoDim; ++i) {
				const auto offset = i * Dim;
				for(int j = 0; j < Dim; ++j) {
					out[j] += mat[offset + j] * in[i];
				}
			}
		}

		bool apply_inverse(const CoPoint &in, Point &out) override
		{
			for(int i = 0; i < Dim; ++i) {
				const auto offset = i * CoDim;
				out[i] = mat_inv[offset] * in[0] + b_inv[i];

				for(int j = 1; j < CoDim; ++j) {
					out[i] += mat_inv[offset + j] * in[j];
				}
			}

            return true;
		}

	// private:
		std::array<T, Dim * CoDim> mat, mat_inv;
		CoVector b;
		Vector b_inv;
	};

	template<typename T, int Dim>
	class AffineTransform<T, Dim, Dim> : public Transform<T, Dim, Dim>{
	public:
		using Vector = moonolith::Vector<T, Dim>;
		using Point = moonolith::Vector<T, Dim>;

		bool apply(const Point &in, Point &out) override
		{
			for(int i = 0; i < Dim; ++i) {
				const auto offset = i * Dim;
				out[i] = mat[offset] * in[0] + b[i];

				for(int j = 1; j < Dim; ++j) {
					out[i] += mat[offset + j] * in[j];
				}
			}

            return true;
		}

		/// @brief out = A^T in
		void apply_to_direction(const Vector &in, Vector &out) const
		{
			for(int i = 0; i < Dim; ++i) {
				out[i] = 0.;
			}

			for(int i = 0; i < Dim; ++i) {
				const auto offset = i * Dim;
				for(int j = 0; j < Dim; ++j) {
					out[j] += mat_inv[offset + j] * in[i];
				}
			}
		}

		/// @brief out = A^-T in
		void apply_inverse_to_direction(const Vector &in, Vector &out) const
		{
			for(int i = 0; i < Dim; ++i) {
				out[i] = 0.;
			}

			for(int i = 0; i < Dim; ++i) {
				const auto offset = i * Dim;
				for(int j = 0; j < Dim; ++j) {
					out[j] += mat[offset + j] * in[i];
				}
			}
		}

		bool apply_inverse(const Point &in, Point &out) override
		{
			for(int i = 0; i < Dim; ++i) {
				const auto offset = i * Dim;
				out[i] = mat_inv[offset] * in[0] + b_inv[i];

				for(int j = 1; j < Dim; ++j) {
					out[i] += mat_inv[offset + j] * in[j];
				}
			}

            return true;
		}

	// private:
		std::array<T, Dim*Dim> mat, mat_inv;
		Vector b, b_inv;
	};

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
	bool make(
		const moonolith::Vector<T, 2> &p0,
		const moonolith::Vector<T, 2> &p1,
		const moonolith::Vector<T, 2> &p2,
		AffineTransform<T, 2> &t)
	{
		auto &mat = t.mat;
		auto &mat_inv = t.mat_inv;
		auto &b = t.b;
		auto &b_inv = t.b_inv;

		//row 0
		mat[0] = p1.x - p0.x;
		mat[1] = p2.x - p0.x;
		
		//row 1
		mat[2] = p1.y - p0.y;
		mat[3] = p2.y - p0.y;

		b = p0; 

		const T det = moonolith::det(mat);
		assert(det > 0.);
		
		if(det <= 0.) {
			return false;
		}

		invert(mat, mat_inv, det);

		b_inv.x = -(mat_inv[0] * b.x + mat_inv[1] * b.y);
		b_inv.y = -(mat_inv[2] * b.x + mat_inv[3] * b.y);
		return true;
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
	bool make(
		const moonolith::Vector<T, 3> &p0,
		const moonolith::Vector<T, 3> &p1,
		const moonolith::Vector<T, 3> &p2,
		const moonolith::Vector<T, 3> &p3,
		AffineTransform<T, 3> &t)
	{
		auto &mat = t.mat;
		auto &mat_inv = t.mat_inv;
		auto &b = t.b;
		auto &b_inv = t.b_inv;


		//row 0
		mat[0] = p1.x - p0.x;
		mat[1] = p2.x - p0.x;
		mat[2] = p3.x - p0.x;
		
		//row 1
		mat[3] = p1.y - p0.y;
		mat[4] = p2.y - p0.y;
		mat[5] = p3.y - p0.y;

		//row 2
		mat[6] = p1.z - p0.z;
		mat[7] = p2.z - p0.z;
		mat[8] = p3.z - p0.z;

		b = p0;

		if(!invert(mat, mat_inv)) {
			return false;
		}

		b_inv.x = -(mat_inv[0] * b.x + mat_inv[1] * b.y + mat_inv[2] * b.z);
		b_inv.y = -(mat_inv[3] * b.x + mat_inv[4] * b.y + mat_inv[5] * b.z);
		b_inv.z = -(mat_inv[6] * b.x + mat_inv[7] * b.y + mat_inv[8] * b.z);
		return true;
	}

	template<typename T>
	bool make(
		const moonolith::Vector<T, 3> &p0,
		const moonolith::Vector<T, 3> &p1,
		const moonolith::Vector<T, 3> &p2,
		AffineTransform<T, 2, 3> &t)
	{
		auto &mat = t.mat;
		auto &mat_inv = t.mat_inv;
		auto &b = t.b;
		auto &b_inv = t.b_inv;


		//row 0
		mat[0] = p1.x - p0.x;
		mat[1] = p2.x - p0.x;
		
		//row 1
		mat[2] = p1.y - p0.y;
		mat[3] = p2.y - p0.y;

		//row 2
		mat[4] = p1.z - p0.z;
		mat[5] = p2.z - p0.z;

		b = p0;

		if(!pseudo_invert<T, 3, 2>(mat, t.mat_inv)) {
			assert(false);
			return false;
		}

		b_inv.x = -(mat_inv[0] * b.x + mat_inv[1] * b.y + mat_inv[2] * b.z);
		b_inv.y = -(mat_inv[3] * b.x + mat_inv[4] * b.y + mat_inv[5] * b.z);
		return true;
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

	template<typename T>
	bool make(
		const moonolith::Vector<T, 4> &p0,
		const moonolith::Vector<T, 4> &p1,
		const moonolith::Vector<T, 4> &p2,
		const moonolith::Vector<T, 4> &p3,
		const moonolith::Vector<T, 4> &p4,
		AffineTransform<T, 4> &t)
	{
		auto &mat = t.mat;
		auto &mat_inv = t.mat_inv;
		auto &b = t.b;
		auto &b_inv = t.b_inv;

		mat[0] = p1.x - p0.x;
		mat[1] = p2.x - p0.x;
		mat[2] = p3.x - p0.x;
		mat[3] = p4.x - p0.x;

		mat[4] = p1.y - p0.y;
		mat[5] = p2.y - p0.y;
		mat[6] = p3.y - p0.y;
		mat[7] = p4.y - p0.y;

		mat[8]  = p1.z - p0.z;
		mat[9]  = p2.z - p0.z;
		mat[10] = p3.z - p0.z;
		mat[11] = p4.z - p0.z;

		mat[12] = p1.w - p0.w;
		mat[13] = p2.w - p0.w;
		mat[14] = p3.w - p0.w;
		mat[15] = p4.w - p0.w;

		b.x = p0.x;
		b.y = p0.y;
		b.z = p0.z;
		b.w = p0.w;

		if(!invert(mat, mat_inv)) {
			return false;
		}

		b_inv.x = -(mat_inv[0]  * b.x + mat_inv[1]  * b.y + mat_inv[2]  * b.z + mat_inv[3]  * b.w);
		b_inv.y = -(mat_inv[4]  * b.x + mat_inv[5]  * b.y + mat_inv[6]  * b.z + mat_inv[7]  * b.w);
		b_inv.z = -(mat_inv[8]  * b.x + mat_inv[9]  * b.y + mat_inv[10] * b.z + mat_inv[11] * b.w);
		b_inv.w = -(mat_inv[12] * b.x + mat_inv[13] * b.y + mat_inv[14] * b.z + mat_inv[15] * b.w);
		return true;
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

	template<typename T>
	bool make(
		const moonolith::Vector<T, 2> &p0,
		const moonolith::Vector<T, 2> &p1,
		AffineTransform<T, 1, 2> &t)
	{
		auto &mat = t.mat;
		auto &mat_inv = t.mat_inv;
		auto &b = t.b;
		auto &b_inv = t.b_inv;

		mat[0] = p1.x - p0.x;
		mat[1] = p1.y - p0.y;

		b = p0;

		if(!pseudo_invert<T, 2, 1>(mat, t.mat_inv)) {
			assert(false);
			return false;
		}

		b_inv.x = -(mat_inv[0] * b.x + mat_inv[1] * b.y);
		return true;
	}


	template<typename T>
	bool make(
		const moonolith::Vector<T, 2> &p0,
		const moonolith::Vector<T, 2> &p1,
		AffineTransform<T, 2, 2> &t)
	{
		auto &mat = t.mat;
		auto &mat_inv = t.mat_inv;
		auto &b = t.b;
		auto &b_inv = t.b_inv;

		auto u = p1 - p0;
		Vector<T, 2> n(-u.y, u.x);
		n /= length(n);

		mat[0] = u.x;
		mat[1] = n.x;
		mat[2] = u.y;
		mat[3] = n.y;

		b = p0;
		
		const T det = moonolith::det(mat);
		assert(det > 0.);
		
		if(det <= 0.) {
			return false;
		}

		invert(mat, mat_inv, det);

		b_inv.x = -(mat_inv[0] * b.x + mat_inv[1] * b.y);
		b_inv.y = -(mat_inv[2] * b.x + mat_inv[3] * b.y);
		return true;
	}

	template<typename T>
	bool make(
		const moonolith::Vector<T, 4> &p0,
		const moonolith::Vector<T, 4> &p1,
		const moonolith::Vector<T, 4> &p2,
		const moonolith::Vector<T, 4> &p3,
		AffineTransform<T, 3, 4> &t)
	{
		auto &mat = t.mat;
		auto &mat_inv = t.mat_inv;
		auto &b = t.b;
		auto &b_inv = t.b_inv;

		mat[0] = p1.x - p0.x;
		mat[1] = p2.x - p0.x;
		mat[2] = p3.x - p0.x;


		mat[3] = p1.y - p0.y;
		mat[4] = p2.y - p0.y;
		mat[5] = p3.y - p0.y;

		mat[6]  = p1.z - p0.z;
		mat[7]  = p2.z - p0.z;
		mat[8]  = p3.z - p0.z;

		mat[9]  = p1.w - p0.w;
		mat[10] = p2.w - p0.w;
		mat[11] = p3.w - p0.w;

		b = p0;

		if(!pseudo_invert<T, 4, 3>(mat, t.mat_inv)) {
			assert(false);
			return false;
		}

		b_inv.x = -(mat_inv[0]  * b.x + mat_inv[1]  * b.y + mat_inv[2]  * b.z + mat_inv[3]  * b.w);
		b_inv.y = -(mat_inv[4]  * b.x + mat_inv[5]  * b.y + mat_inv[6]  * b.z + mat_inv[7]  * b.w);
		b_inv.z = -(mat_inv[8]  * b.x + mat_inv[9]  * b.y + mat_inv[10] * b.z + mat_inv[11] * b.w);
		return true;
	}


	template<typename T, int Dim>
	T measure(const AffineTransform<T, Dim, Dim> &trafo)
	{
		return det(trafo.mat);
	}

	template<typename T, int Dim, int CoDim>
	T measure(const AffineTransform<T, Dim, CoDim> &trafo)
	{
		return pseudo_det<T, CoDim, Dim>(trafo.mat);
	}
}

#endif //MOONOLITH_AFFINE_TRANSFORM_HPP
