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

	template<Integer Dimension, typename Real>
	class AABB : public Describable, public Serializable {

		void read(InputStream &is) override
		{
			for(Integer i = 0; i < Dimension; ++i) {
				is >> min_[i];
				is >> max_[i];
			}
		}

		void write(InputStream &os) const override
		{
			for(Integer i = 0; i < Dimension; ++i) {
				os << min_[i];
				os << max_[i];
			}
		}

		bool intersects(const AABB &bound) const
		{
			for(Integer i = 0; i < Dimension; ++i) {
				if(min_[i] > bound.max_[i] || max_[i] < bound.min_[i]) {
					return false;
				}
			}

			return true;
		}

		inline double min(const Integer coord) const
		{
			return min_[coord];
		}

		inline double max(const Integer coord) const
		{
			return max_[coord];
		}

		inline void set_min(const Integer coord, const double value) 
		{
			min_[coord] = value;
		}

		inline void set_max(const Integer coord, const double value) 
		{
			max_[coord] = value;
		}

		//expands to contain the union of this and bound
		virtual AABB &operator +=(const AABB &bound)
		{
			for(Integer i = 0; i < Dimension; ++i) {
				min_[i] = std::min(min_[i], bound.min_[i]);
				max_[i] = std::max(max_[i], bound.max_[i]);
			}

			return *this;
		}

		virtual AABB &operator +=(const std::array<double, Dimension> &point)
		{
			for(Integer i = 0; i < Dimension; ++i) {
				min_[i] = std::min(min_[i], point[i]);
				max_[i] = std::max(max_[i], point[i]);
			}

			return *this;
		}

		virtual bool empty() const
		{
			return max_[0] < min_[0];
		}

		//puts this in the intial state
		virtual void clear()
		{
			std::fill(std::begin(min_), std::end(min_), std::numeric_limits<double>::max());
			std::fill(std::begin(max_), std::end(max_), -std::numeric_limits<double>::max());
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

		std::array<double, Dimension> min_, max_;
	};

	template<Integer Dimension, typename Real>
	struct AABBWithSpan  : public Describable, public Serializable {

		void apply_read_write(Stream &stream)
		{
			stream & static_bound_;
			stream & dynamic_bound_;
		}

		virtual bool intersects(const AABBWithSpan &bound) const
		{
			return static_bound_.intersects(bound.static_bound_) && 
			dynamic_bound_.intersects(bound.dynamic_bound_);
		}

		inline double min(const Integer coord) const
		{
			return static_bound_.min(coord);
		}

		inline double max(const Integer coord) const
		{
			return static_bound_.max(coord);
		}

		inline void set_min(const Integer coord, const double value) 
		{
			static_bound_.set_min(coord, value);
		}

		inline void set_max(const Integer coord, const double value) 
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

		virtual AABBWithSpan &operator +=(const std::vector<double> &point)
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

		AABBWithSpan()
		{
			clear();
		}

		void describe(std::ostream &os) const
		{
			os << "Static bound:\n"  << static_bound_  << "\n";
			os << "Dynamic bound:\n" << dynamic_bound_ << "\n";
		}

		inline AABB<Dimension, Real> &static_bound() { return static_bound_; }
		inline const AABB<Dimension, Real> &static_bound() const { return static_bound_; }

		inline AABB<Dimension, Real> &dynamic_bound() { return dynamic_bound_; }
		inline const AABB<Dimension, Real> &dynamic_bound() const { return dynamic_bound_; }

	private:
		
		AABB<Dimension, Real> static_bound_;

		 //preferably another more describtive type
		AABB<Dimension, Real> dynamic_bound_;
	};

//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

	template<Integer Dimension, class Bound>
	class TestData : public Serializable, public Describable {
	public:
		Bound bound;

		const Bound &bound() const
		{
			return bound;
		}

		Bound &bound()
		{
			return bound;
		}

		void apply_read_write(Stream &stream) override
		{
			stream & bound;
		}

		void describe(std::ostream &os) const
		{
			bound.describe(os);
		}
	};

	template<Integer _Dimension>
	struct TestTraits {
		enum {
			Dimension = _Dimension
		};

		typedef moonolith::AABB<Dimension, double> Bound;
		typedef moonolith::TestData<Dimension> DataType;
	};

	template<Integer _Dimension>
	struct TestTraitsWithSpan {
		enum {
			Dimension = _Dimension
		};

		typedef AABBWithSpan<Dimension, double> Bound;
		typedef TestData<Dimension, Bound> DataType;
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
			std::shared_ptr<TestTreeWithSpan> ret = make_shared<TestTreeWithSpan>();
			std::shared_ptr< NTreeWithSpanMutatorFactory<TestTreeWithSpan> > factory =std:: make_shared< NTreeWithSpanMutatorFactory<TestTreeWithSpan> >();
			factory->set_refine_params(20, 6);
			ret->set_mutator_factory(factory);
			return ret;
		}

		TestTreeWithSpan()
		{}
	};

	template<class Iterator, typename Real>
	void fill_random(const Iterator &begin, const Iterator &end, const Real &lower_bound, const Real &upper_bound)
	{
		const Real range = upper_bound - lower_bound;
		for(auto it = begin; it != end; ++it) {
			*it = lower_bound + static_cast<Real>(rand())/RAND_MAX * range;
		}
	}

	template<class TreeT, Integer Dimension>
	std::shared_ptr<TreeT> build_test_tree(const Integer n = 10)
	{
		using namespace express;
		typedef typename TreeT::DataType DataT;



		Communicator world;
		srand(world.rank());
		bool isOdd = world.rank() % 2;

		std::shared_ptr<TreeT> tree = TreeT::New();
		tree->reserve(n + 2);

		DataT d1, d2;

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

		std::array<double, Dimension> x1, x2, eps;

		for(Integer i = 0; i < n; ++i) {
			DataT d;
			if(isOdd) {
				fill_random(x1.begin(), x1.end(), 0, 99);
			} else {
				fill_random(x1.begin(), x1.end(), -100, -2);
			}

			fill_random(eps.begin(), eps.end(), -10, 10);
			x2 = x1 + eps;

			d.bound() += x1;
			d.bound() += x2;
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

	void run_tests()
	{
		auto tree_ptr = build_test_tree<TestTreeWithSpan<2>, 2>(10);
	}
}

#endif //MOONOLITH_TEST_TREES_HPP


