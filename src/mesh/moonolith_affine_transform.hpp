#ifndef MOONOLITH_AFFINE_TRANSFORM_HPP
#define MOONOLITH_AFFINE_TRANSFORM_HPP

#include "moonolith_expanding_array.hpp"
#include "moonolith_vector.hpp"

#include <array>

namespace moonolith {
	template<typename T, int Dim>
	class AffineTransform {
	public:
		using Vector = moonolith::Vector<T, Dim>;
		using Point = moonolith::Vector<T, Dim>;

		void apply(const Point &in, Point &out) const
		{
			for(int i = 0; i < Dim; ++i) {
				const auto offset = i * Dim;
				out[i] = mat[offset] * in[0] + b[i];

				for(int j = 1; j < Dim; ++j) {
					out[i] += mat[offset + j] * in[j];
				}
			}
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
					out[j] += mat[offset + j] * in[i];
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
					out[j] += mat_inv[offset + j] * in[i];
				}
			}
		}

		void apply_inverse(const Point &in, Point &out) const
		{
			for(int i = 0; i < Dim; ++i) {
				const auto offset = i * Dim;
				out[i] = mat_inv[offset] * in[0] + b_inv[i];

				for(int j = 1; j < Dim; ++j) {
					out[i] += mat_inv[offset + j] * in[j];
				}
			}
		}

	// private:
		std::array<T, Dim*Dim> mat, mat_inv;
		Vector b, b_inv;
	};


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

		const T det = mat[0] * mat[3] - mat[2] * mat[1];
		assert(det > 0.);
		
		if(det <= 0.) {
			return false;
		}

		mat_inv[0] =  mat[3]/det;
		mat_inv[1] = -mat[1]/det;
		mat_inv[2] = -mat[2]/det;
		mat_inv[3] =  mat[0]/det;

		b_inv.x = -(mat_inv[0] * b.x + mat_inv[1] * b.y);
		b_inv.y = -(mat_inv[2] * b.x + mat_inv[3] * b.y);
		return true;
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

		const T det =  mat[0] * mat[4] * mat[8]  +
					   mat[1] * mat[5] * mat[6]  +
					   mat[2] * mat[3] * mat[7]  -
					   mat[0] * mat[5] * mat[7]  -
					   mat[1] * mat[3] * mat[8]  -
					   mat[2] * mat[4] * mat[6];
		
		assert(det > 0.);
		
		if(det <= 0.) {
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

		b_inv.x = -(mat_inv[0] * b.x + mat_inv[1] * b.y + mat_inv[2] * b.z);
		b_inv.y = -(mat_inv[3] * b.x + mat_inv[4] * b.y + mat_inv[5] * b.z);
		b_inv.z = -(mat_inv[6] * b.x + mat_inv[7] * b.y + mat_inv[8] * b.z);
		return true;
	}
}

#endif //MOONOLITH_AFFINE_TRANSFORM_HPP
