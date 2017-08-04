#ifndef MOONOLITH_AABB_HPP
#define MOONOLITH_AABB_HPP

#include "moonolith_describable.hpp"
#include "moonolith_serializable.hpp"

namespace moonolith {

	template<Integer Dimension, typename T>
	class AABB : public Describable, public Serializable {
	public:
		void read(InputStream &is) override
		{
			for(Integer i = 0; i < Dimension; ++i) {
				is >> min_[i];
				is >> max_[i];
			}
		}

		void write(OutputStream &os) const override
		{
			for(Integer i = 0; i < Dimension; ++i) {
				os << min_[i];
				os << max_[i];
			}
		}

		bool intersects(const AABB &bound) const
		{
			for(Integer i = 0; i < Dimension; ++i) {
				if(min(i) > bound.max(i) || max(i) < bound.min(i)) {
					return false;
				}
			}

			return true;
		}

		inline T min(const Integer coord) const
		{
			return min_[coord];
		}

		inline T max(const Integer coord) const
		{
			return max_[coord];
		}

		inline void set_min(const Integer coord, const T value) 
		{
			min_[coord] = value;
		}

		inline void set_max(const Integer coord, const T value) 
		{
			max_[coord] = value;
		}

		//expands to contain the union of this and bound
		virtual AABB &operator +=(const AABB &bound)
		{
			for(Integer i = 0; i < Dimension; ++i) {
				set_min(i, std::min(min(i), bound.min(i)));
				set_max(i, std::max(max(i), bound.max(i)));
			}

			return *this;
		}

		virtual AABB &operator +=(const std::array<T, Dimension> &point)
		{
			for(Integer i = 0; i < Dimension; ++i) {
				set_min(i, std::min(min(i), point[i]));
				set_max(i, std::max(max(i), point[i]));
			}

			return *this;
		}

		virtual bool empty() const
		{
			return max(0) < min(0);
		}

		//puts this in the intial state
		virtual void clear()
		{
			std::fill(std::begin(min_), std::end(min_), std::numeric_limits<T>::max());
			std::fill(std::begin(max_), std::end(max_), -std::numeric_limits<T>::max());
		}

		AABB()
		{
			clear();
		}

		void describe(std::ostream &os) const
		{
			for(Integer i = 0; i < Dimension; ++i) {
				os << "["; 
				os << min_[i] << ", ";
				os << max_[i] << "]\n";
			}
		}

		static inline Integer n_dims() 
		{
			return Dimension;
		}

		std::array<T, Dimension> min_, max_;
	};

	template<Integer Dimension, typename T>
	class AABBWithSpan  : public Describable, public Serializable {
	public:
		typedef moonolith::AABB<Dimension, T> StaticBound;
		typedef moonolith::AABB<Dimension, T> DynamicBound;

		void read(InputStream &is) override
		{
			static_bound_.read(is);
			dynamic_bound_.read(is);
		}

		void write(OutputStream &os) const override
		{
			static_bound_.write(os);
			dynamic_bound_.write(os);
		}

		virtual bool intersects(const AABBWithSpan &bound) const
		{
			return static_bound_.intersects(bound.static_bound_) && 
				   dynamic_bound_.intersects(bound.dynamic_bound_);
		}

		inline T min(const Integer coord) const
		{
			return static_bound_.min(coord);
		}

		inline T max(const Integer coord) const
		{
			return static_bound_.max(coord);
		}

		inline void set_min(const Integer coord, const T value) 
		{
			static_bound_.set_min(coord, value);
		}

		inline void set_max(const Integer coord, const T value) 
		{
			static_bound_.set_max(coord, value);
		}

		//expands to contain the union of this and AABBWithSpan
		virtual AABBWithSpan &operator +=(const AABBWithSpan &bound)
		{
			static_bound_  += bound.static_bound_;
			dynamic_bound_ += bound.dynamic_bound_;
			return *this;
		}

		virtual AABBWithSpan &operator +=(const std::array<T, Dimension> &point)
		{
			static_bound_ += point;
			dynamic_bound_ += point;
			return *this;
		}

		virtual bool empty() const
		{
			return static_bound_.empty();
		}

			//puts this in the intial state
		virtual void clear()
		{
			static_bound_.clear();
			dynamic_bound_.clear();
		}

		static inline Integer n_dims() 
		{
			return Dimension;
		}

		AABBWithSpan()
		{
			clear();
		}

		void describe(std::ostream &os) const
		{
			os << "Static bound:\n"  << static_bound_  << "\n";
			os << "Dynamic bound:\n" << dynamic_bound_ << "\n";
		}

		inline AABB<Dimension, T> &static_bound() { return static_bound_; }
		inline const AABB<Dimension, T> &static_bound() const { return static_bound_; }

		inline AABB<Dimension, T> &dynamic_bound() { return dynamic_bound_; }
		inline const AABB<Dimension, T> &dynamic_bound() const { return dynamic_bound_; }

	private:
		
		AABB<Dimension, T> static_bound_;

		 //preferably another more describtive type
		AABB<Dimension, T> dynamic_bound_;
	};

}

#endif //MOONOLITH_AABB_HPP
