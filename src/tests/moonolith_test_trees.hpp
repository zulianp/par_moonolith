#ifndef MOONOLITH_TEST_TREES_HPP
#define MOONOLITH_TEST_TREES_HPP


#include "moonolith_tree.hpp"
#include "moonolith_n_tree_mutator_factory.hpp"
#include "moonolith_describe.hpp"
#include "moonolith_lookup_table_builder.hpp"
#include "moonolith_n_tree_bound_synchronize.hpp"
#include "moonolith_check_can_refine.hpp"
#include "moonolith_exchange.hpp"
#include "moonolith_n_tree_with_span_mutator_factory.hpp"

#include <array>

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

//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

	template<Integer Dimension, class Bound>
	class TestData : public Serializable, public Describable {
	public:

		Integer handle_;
		Bound bound_;

		TestData(const Integer handle = -1)
		: handle_(handle)
		{}

		const Bound &bound() const
		{
			return bound_;
		}

		Bound &bound()
		{
			return bound_;
		}

		void apply_read_write(Stream &stream) override
		{
			stream & handle_;
			stream & bound_;
		}

		void describe(std::ostream &os) const
		{
			bound_.describe(os);
		}

		inline Integer handle() const
		{
			return handle_;
		}

		inline void set_handle(const Integer handle)
		{
			handle_ = handle;
		}

		inline Integer tag() const
		{
			return -1;
		}
	};

	template<Integer _Dimension>
	struct TestTraits {
		enum {
			Dimension = _Dimension
		};

		typedef moonolith::AABB<Dimension, double> Bound;
		typedef moonolith::TestData<Dimension, Bound> DataType;
	};

	template<Integer _Dimension>
	struct TestTraitsWithSpan {
		enum {
			Dimension = _Dimension
		};

		typedef moonolith::AABBWithSpan<Dimension, double> Bound;
		typedef moonolith::TestData<Dimension, Bound> DataType;
	};


	template<Integer Dimension>
	class TestTree : public Tree< TestTraits<Dimension> > {
	public:
		typedef TestTraits<Dimension> Traits;

		static std::shared_ptr<TestTree> New()
		{
			std::shared_ptr<TestTree> ret = std::make_shared<TestTree>();
			std::shared_ptr< NTreeMutatorFactory<TestTree> > factory = std::make_shared< NTreeMutatorFactory<TestTree> >();
			factory->set_refine_params(20, 6);
			ret->set_mutator_factory(factory);
			return ret;
		}

		TestTree()
		{}
	};

	template<Integer Dimension>
	class TestTreeWithSpan : public Tree< TestTraitsWithSpan<Dimension> > {
	public:
		typedef TestTraitsWithSpan<Dimension> Traits;

		static std::shared_ptr<TestTreeWithSpan> New()
		{
			std::shared_ptr<TestTreeWithSpan> ret = std::make_shared<TestTreeWithSpan>();
			std::shared_ptr< NTreeWithSpanMutatorFactory<TestTreeWithSpan> > factory =std:: make_shared< NTreeWithSpanMutatorFactory<TestTreeWithSpan> >();
			factory->set_refine_params(20, 6);
			ret->set_mutator_factory(factory);
			return ret;
		}

		TestTreeWithSpan()
		{}
	};

	template<class Iterator, typename T>
	void fill_random(const Iterator &begin, const Iterator &end, const T &lower_bound, const T &upper_bound)
	{
		const T range = upper_bound - lower_bound;
		for(auto it = begin; it != end; ++it) {
			*it = lower_bound + static_cast<T>(rand())/RAND_MAX * range;
		}
	}

	template<class TreeT, Integer Dimension>
	std::shared_ptr<TreeT> build_test_tree(const Integer n = 10)
	{
		typedef typename TreeT::DataType DataT;

		Communicator world;
		srand(world.rank());
		bool is_odd = world.rank() % 2;

		std::shared_ptr<TreeT> tree = TreeT::New();
		tree->reserve(n + 2);

		DataT d1(0), d2(1);

		std::array<double, Dimension> min1, min2, max1, max2;
		std::fill(min1.begin(), min1.end(), -1.);
		std::fill(min2.begin(), min2.end(), -0.5);
		std::fill(max1.begin(), max1.end(), 0.5);
		std::fill(max2.begin(), max2.end(), 1.);

		d1.bound() += min1;
		d1.bound() += max1;

		d2.bound() += min2;
		d2.bound() += max2;

		DataHandle dh1 = tree->insert(d1); 	assert(!DataHandle::is_null(dh1));
		DataHandle dh2 = tree->insert(d2);	assert(!DataHandle::is_null(dh2));

		std::array<double, Dimension> x1, x2;

		for(Integer i = 0; i < n; ++i) {
			DataT d(2 + i);
			if(is_odd) {
				fill_random(x1.begin(), x1.end(), 0, 99);
				fill_random(x2.begin(), x2.end(), 0, 99);
			} else {
				fill_random(x1.begin(), x1.end(), -100, -2);
				fill_random(x2.begin(), x2.end(), -100, -2);
			}

			d.bound() += x1;
			d.bound() += x2;

			tree->insert(d);
		}

		return tree;
	}

	template<class Tree>
	class MakeImmutable : public Visitor<typename Tree::Traits> {
	public:
		typedef typename Tree::Traits Traits;

		virtual NavigatorOption visit(Node<Traits> &node, TreeMemory<Traits> &) {
			node.make_immutable();
			return CONTINUE;
		}
	};

	void run_tests();
}

#endif //MOONOLITH_TEST_TREES_HPP


