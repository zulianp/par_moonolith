// #ifndef MOONOLITH_TEST_TREES_HPP
// #define MOONOLITH_TEST_TREES_HPP

// // #include "moonolith_Base.hpp"
// // #include "moonolith_CutLibppTesting.hpp"
// // #include "Express.hpp"
// // #include "moonolith_Tree.hpp"
// // #include "moonolith_NTreeMutatorFactory.hpp"
// // #include "moonolith_Describe.hpp"
// // #include "moonolith_LookUpTableBuilder.hpp"
// // #include "moonolith_NTreeBoundSynchronize.hpp"
// // #include "moonolith_CheckCanRefine.hpp"
// // #include "moonolith_Exchange.hpp"
// // #include "moonolith_NTreeWithSpanMutatorFactory.hpp"

// namespace moonolith {

// 		template<SizeType Dimension>
// 		struct TestBound  : public cutk::Describable, public cutk::Serializable {
// 			typedef express::Matrix<double, Dimension, 1> Vectord;
// 			typedef express::Matrix<SizeType, Dimension, 1> Vectori;

// 			void applyRW(cutk::Stream &stream)
// 			{
// 				stream & _min;
// 				stream & _max;
// 			}

// 			virtual bool intersects(const TestBound &bound) const
// 			{
// 				for(SizeType i = 0; i < Dimension; ++i) {
// 					if(_min[i] > bound._max[i] || _max[i] < bound._min[i]) {
// 						return false;
// 					}
// 				}

// 				return true;
// 			}

// 			static bool HasSpanCtrl()
// 			{
// 				return false;
// 			}

// 			inline double getMinAt(const SizeType coord) const
// 			{
// 				return _min[coord];
// 			}

// 			inline double getMaxAt(const SizeType coord) const
// 			{
// 				return _max[coord];
// 			}

// 			inline void setMinAt(const SizeType coord, const double value) 
// 			{
// 				_min[coord] = value;
// 			}

// 			inline void setMaxAt(const SizeType coord, const double value) 
// 			{
// 				_max[coord] = value;
// 			}

// 			//expands to contain the union of this and bound
// 			virtual TestBound &operator +=(const TestBound &bound)
// 			{
// 				_min.takeSmaller(bound._min);
// 				_max.takeGreater(bound._max);
// 				return *this;
// 			}

// 			virtual TestBound &operator +=(const Vectord &point)
// 			{
// 				_min.takeSmaller(point);
// 				_max.takeGreater(point);
// 				return *this;
// 			}

// 			virtual bool isEmpty() const
// 			{
// 				return _max[0] < _min[0];
// 			}

// 			//puts this in the intial state
// 			virtual void clear()
// 			{
// 				_min.allSet(std::numeric_limits<double>::max());
// 				_max.allSet(-std::numeric_limits<double>::max());
// 			}

// 			TestBound()
// 			{
// 				clear();
// 			}

// 			void describe(std::ostream &os) const
// 			{
// 				os << "min: " << _min;
// 				os << "max: " << _max << "\n";
// 			}

// 			Vectord _min, _max;
// 		};


// 		template<SizeType Dimension>
// 		struct TestBoundWithSpan  : public cutk::Describable, public cutk::Serializable {
// 			typedef express::Matrix<double, Dimension, 1> Vectord;
// 			typedef express::Matrix<SizeType, Dimension, 1> Vectori;

// 			void applyRW(cutk::Stream &stream)
// 			{
// 				stream & _staticBound;
// 				stream & _dynamicBound;
// 			}

// 			virtual bool intersects(const TestBoundWithSpan &bound) const
// 			{
// 				return _staticBound.intersects(bound._staticBound) && _dynamicBound.intersects(bound._dynamicBound);
// 			}

// 			inline double getMinAt(const SizeType coord) const
// 			{
// 				return _staticBound.getMinAt(coord);
// 			}

// 			inline double getMaxAt(const SizeType coord) const
// 			{
// 				return _staticBound.getMaxAt(coord);
// 			}

// 			inline void setMinAt(const SizeType coord, const double value) 
// 			{
// 				_staticBound.setMinAt(coord, value);
// 			}

// 			inline void setMaxAt(const SizeType coord, const double value) 
// 			{
// 				_staticBound.setMaxAt(coord, value);
// 			}

// 			//expands to contain the union of this and TestBoundWithSpan
// 			virtual TestBoundWithSpan &operator +=(const TestBoundWithSpan &bound)
// 			{
// 				_staticBound += bound._staticBound;
// 				_dynamicBound += bound._dynamicBound;
// 				return *this;
// 			}

// 			virtual TestBoundWithSpan &operator +=(const Vectord &point)
// 			{
// 				_staticBound += point;
// 				_dynamicBound += point;
// 				return *this;
// 			}

// 			virtual bool isEmpty() const
// 			{
// 				return _staticBound.isEmpty();
// 			}

// 			//puts this in the intial state
// 			virtual void clear()
// 			{
// 				_staticBound.clear();
// 				_dynamicBound.clear();
// 			}

// 			TestBoundWithSpan()
// 			{
// 				clear();
// 			}

// 			void describe(std::ostream &os) const
// 			{
// 				os << "Static bound:\n"  << _staticBound  << "\n";
// 				os << "Dynamic bound:\n" << _dynamicBound << "\n";
// 			}

// 			inline TestBound<Dimension> &staticBound() { return _staticBound; }
// 			inline const TestBound<Dimension> &staticBound() const { return _staticBound; }

// 			inline TestBound<Dimension> &dynamicBound() { return _dynamicBound; }
// 			inline const TestBound<Dimension> &dynamicBound() const { return _dynamicBound; }
// private:
// 			TestBound<Dimension> _staticBound;
// 			TestBound<Dimension> _dynamicBound; //preferably another more describtive type
// 		};

// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

// 		template<SizeType Dimension, class Bound = TestBound<Dimension> >
// 		struct TestData : public cutk::Serializable {
// 			Bound _bound;

// 			const Bound &getBound() const
// 			{
// 				return _bound;
// 			}


// 			Bound &getBound()
// 			{
// 				return _bound;
// 			}


// 			void applyRW(cutk::Stream &stream)
// 			{
// 				stream & _bound;
// 			}


// 			friend std::ostream &operator <<(std::ostream &os, const TestData &data)
// 			{
// 				os << data._bound;
// 				return os;
// 			}
// 		};

// 		template<SizeType _Dimension>
// 		struct TestTraits {
// 			enum {
// 				Dimension = _Dimension
// 			};

// 			typedef TestBound<Dimension> Bound;
// 			typedef TestData<Dimension> DataType;
// 		};

// 		template<SizeType _Dimension>
// 		struct TestTraitsWithSpan {
// 			enum {
// 				Dimension = _Dimension
// 			};

// 			typedef TestBoundWithSpan<Dimension> Bound;
// 			typedef TestData<Dimension, Bound> DataType;
// 		};

// 		template<SizeType Dimension>
// 		class TestTree : public Tree< TestTraits<Dimension> > {
// 		public:
// 			typedef TestTraits<Dimension> Traits;

// 			static cutk::shared_ptr<TestTree> New()
// 			{
// 				cutk::shared_ptr<TestTree> ret = cutk::make_shared<TestTree>();
// 				cutk::shared_ptr< NTreeMutatorFactory<TestTree> > factory = cutk::make_shared< NTreeMutatorFactory<TestTree> >();
// 				factory->setRefineParams(20, 6);
// 				ret->setMutatorFactory(factory);
// 				return ret;
// 			}

// 			TestTree()
// 			{}
// 		};

// 		template<SizeType Dimension>
// 		class TestTreeWithSpan : public Tree< TestTraitsWithSpan<Dimension> > {
// 		public:
// 			typedef TestTraitsWithSpan<Dimension> Traits;

// 			static cutk::shared_ptr<TestTreeWithSpan> New()
// 			{
// 				cutk::shared_ptr<TestTreeWithSpan> ret = cutk::make_shared<TestTreeWithSpan>();
// 				cutk::shared_ptr< NTreeWithSpanMutatorFactory<TestTreeWithSpan> > factory = cutk::make_shared< NTreeWithSpanMutatorFactory<TestTreeWithSpan> >();
// 				factory->setRefineParams(20, 6);
// 				ret->setMutatorFactory(factory);
// 				return ret;
// 			}

// 			TestTreeWithSpan()
// 			{}
// 		};

// 		template<class TreeT, SizeType Dimension>
// 		cutk::shared_ptr<TreeT> BuildTestTree(const SizeType n = 10)
// 		{
// 			using namespace express;
// 			typedef typename TreeT::DataType DataT;
// 			typedef express::Matrix<double, Dimension, 1> Vectord;
// 			typedef express::Matrix<SizeType, Dimension, 1> Vectori;

// #ifdef WITH_MPI
// 			Communicator world;
// 			srand(world.rank());
// 			bool isOdd = world.rank() % 2;
// #else
// 			bool isOdd = false;
// #endif //WITH_MPI


// 			cutk::shared_ptr<TreeT> tree = TreeT::New();
// 			tree->reserve(n+2);

// 			DataT d1, d2;

// 			Vectord min1, min2, max1, max2;
// 			min1.allSet(-1);
// 			min2.allSet(-0.5);
// 			max1.allSet(0.5);
// 			max2.allSet(1);

// 			d1.getBound() += min1;
// 			d1.getBound() += max1;

// 			d2.getBound() += min2;
// 			d2.getBound() += max2;

// 			// tree->editingBegin();
// 			DataHandle dh1 = tree->insert(d1); 	CUTK_TEST_ASSERT(!DataHandle::IsNull(dh1));
// 			DataHandle dh2 = tree->insert(d2);	CUTK_TEST_ASSERT(!DataHandle::IsNull(dh2));

// 			Vectord x1, x2, eps;

// 			for(SizeType i = 0; i < n; ++i) {
// 				DataT d;
// 				if(isOdd) {
// 					x1.random(0, 99);
// 				} else {
// 					x1.random(-100, -2);
// 				}

// 				eps.random(-10, 10);
// 				x2 = x1 + eps;

// 				d.getBound() += x1;
// 				d.getBound() += x2;
// 				d.getBound() += x1;
// 				d.getBound() += x2;
// 				tree->insert(d);
// 			}

// 			return tree;
// 		}

// 		template<class Tree>
// 		class MakeImmutable : public Visitor<typename Tree::Traits> {
// 		public:
// 			typedef typename Tree::Traits Traits;
// 			virtual NavigatorOption visit(Node<Traits> &node, TreeMemory<Traits> &memory) {
// 				CUTK_UNUSED(memory);
// 				node.makeImmutable();
// 				return CONTINUE;
// 			}
// 		};

// 	void run_tests();
// }

// #endif //MOONOLITH_TEST_TREES_HPP


