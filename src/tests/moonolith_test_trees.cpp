

#include "moonolith_test_trees.hpp"
#include "moonolith_synch_lookup_table_builder.hpp"
#include "moonolith_asynch_lookup_table_builder.hpp"

// using namespace express;

namespace moonolith {


// 		CUTK_TEST_CLASS(CutLibppTest) {

// 			CUTK_TEST_SUITE_BEGIN( CutLibppTest );
// 			CUTK_ADD_TEST_CASE( testLocalNTree );
// 			CUTK_ADD_TEST_CASE( testLocalNTreeWithSpan );
// #ifdef WITH_MPI
// 			CUTK_ADD_TEST_CASE( testNTreeLookUpTableBuilder );
// 			CUTK_ADD_TEST_CASE( testNTreeExchange );
// 			CUTK_ADD_TEST_CASE( testNTreeWithSpanLookUpTableBuilder );
// 			CUTK_ADD_TEST_CASE( testNTreeWithSpanExchange );
// #endif //WITH_MPI
// 			CUTK_TEST_SUITE_END( CutLibppTest );

// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// ////////////////////////////////////////////////////////// TEST NTREE ///////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

	template<class TreeT, int DIM>
	void test_local_tree(const bool verbose = false)
	{
				//testing it in R^DIM
		typedef typename TreeT::DataType DataT;
		std::shared_ptr<TreeT> tree = build_test_tree<TreeT, DIM>(200);

		tree->refine();

		MakeImmutable<TreeT> mImmutable;
		tree->walk(mImmutable);

		if(verbose) {
			DescribeWithGeom<TreeT> desc(logger() );
			tree->walk(desc);
		}

				// std::cout << "xxxxxxxxxxxxxxxxxxxxxxx" << std::endl;
		std::shared_ptr< CheckCanRefine<TreeT> > check = std::make_shared< CheckCanRefine<TreeT> >();
		tree->apply(check);
				// std::cout << "xxxxxxxxxxxxxxxxxxxxxxx" << std::endl;

		assert(!check->success());


		DataT &d1 = tree->data(0);
		std::shared_ptr< Iterable<DataHandle> > result;
		bool ok = tree->match(d1, result);
		assert(ok);
	}


// #ifdef WITH_MPI

	template<class TreeT, int DIM>
	void test_lookup_table_builder(const bool verbose = false)
	{

		Communicator world;
		world.barrier();

		std::shared_ptr<TreeT> tree = build_test_tree<TreeT, DIM>(1000);

		AsynchLookUpTableBuilder<TreeT> builder;
		builder.set_verbose(verbose);

		std::shared_ptr<LookUpTable> table = std::make_shared<LookUpTable>();
		bool ok = builder.build_for(world, *tree,  table);
		assert( table->check_consistency(world) );

		if(!ok) {
			if(world.is_alone()) {
				std::cerr << "[Warning] Test needs more than one process" << std::endl; 
				return;
			} 
			std::cerr << "[Error] Something wrong happened" << std::endl; 
			return;
		}

		if(table->empty()) {
			std::cout << "[Status] No intersecting subregions in other procs" << std::endl;
		}

		world.barrier();

		if(world.is_root() && verbose) {
			std::cout << "LookUpTable : NodeToProc" << std::endl;
		}


		if(verbose) {
			world.barrier();

			for(int i = 0; i < world.size(); ++i) {
				if(i == world.rank()) {

					logger()  << "--------------------------------------------------------------------------------" << std::endl;
					tree->memory().compute_statistics();
					tree->memory().describe(logger());
					table->describe(logger());
					logger()  << std::flush;
					logger()  << "--------------------------------------------------------------------------------" << std::endl;
				}

				world.barrier();
			}

			world.barrier();
		}
	}

// 			template<class TreeT, int DIM>
// 			void testExchange()
// 			{
// 				typedef typename TreeT::DataType DataT;

// 				bool printAllInfo = false;

// 				Communicator world;
// 				world.barrier();

// 				std::shared_ptr<TreeT> tree = build_test_tree<TreeT, DIM>(1000);

// 				AsynchLookUpTableBuilder<TreeT> builder;
// 				std::shared_ptr<LookUpTable> table = std::make_shared<LookUpTable>();
// 				bool ok = builder.build_for(world, *tree, table);

// 				assert( table->check_consistency(world) ); 
// 				table->compute_statistics(world);
// 				table->describeStats(logger() );


// 				//Exchange<TreeT> ex(table, world);
// 				// express::Array< express::Array<DataT, express::Resizable> > resources;
// 				// ex.apply(*tree, resources);

// 				// if(printAllInfo) {
// 				// 	world.barrier();

// 				// 	for(int i = 0; i < world.size(); ++i) {
// 				// 		if(i == world.rank()) {
// 				// 			logger()  << "--------------------------------------------------------------------------------" << std::endl;
// 				// 			logger()  << resources << std::endl;
// 				// 			logger()  << std::flush;
// 				// 			logger() << "--------------------------------------------------------------------------------" << std::endl;
// 				// 		}

// 				// 		world.barrier();
// 				// 	}

// 				// 	world.barrier();
// 				// }
// 			}
// #endif //WITH_MPI

// 			CUTK_TEST_CASE(CutLibppTest, testLocalNTree)
// 			{
// 				//testing it in R^DIM
// 				{
// 					static const int DIM = 1;
// 					typedef TestTree<DIM> TreeT;
// 					testLocalTree<TreeT, DIM>();
// 				}

// 				{
// 					static const int DIM = 2;
// 					typedef TestTree<DIM> TreeT;
// 					testLocalTree<TreeT, DIM>();
// 				}

// 				{
// 					static const int DIM = 3;
// 					typedef TestTree<DIM> TreeT;
// 					testLocalTree<TreeT, DIM>();
// 				}
// 			}

// #ifdef WITH_MPI
// 			CUTK_TEST_CASE(CutLibppTest, testNTreeLookUpTableBuilder)
// 			{
// 				bool verbose = false;
// 				//testing it in R^DIM
// 				{
// 					static const int DIM = 1;
// 					typedef TestTree<DIM> TreeT;
// 					test_lookup_table_builder<TreeT, DIM>(verbose);
// 				}

// 				if(verbose) logger() << "--------------------------------------------------------------------------------" << std::endl;

// 				{
// 					static const int DIM = 2;
// 					typedef TestTree<DIM> TreeT;
// 					test_lookup_table_builder<TreeT, DIM>();
// 				}

// 				if(verbose) logger() << "--------------------------------------------------------------------------------" << std::endl;

// 				{
// 					static const int DIM = 3;
// 					typedef TestTree<DIM> TreeT;
// 					test_lookup_table_builder<TreeT, DIM>(verbose);
// 				}

// 				if(verbose) logger() << "--------------------------------------------------------------------------------" << std::endl;

// 			}

// 			CUTK_TEST_CASE(CutLibppTest, testNTreeExchange)
// 			{
// 				{
// 					static const int DIM = 1;
// 					typedef TestTree<DIM> TreeT;
// 					testExchange<TreeT, DIM>();
// 				}

// 				{
// 					static const int DIM = 2;
// 					typedef TestTree<DIM> TreeT;
// 					testExchange<TreeT, DIM>();
// 				}

// 				{
// 					static const int DIM = 3;
// 					typedef TestTree<DIM> TreeT;
// 					testExchange<TreeT, DIM>();
// 				}
// 			}
// #endif //WITH_MPI

// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// ////////////////////////////////////////////////////////// TEST NTREE WITH SPAN //////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// 			CUTK_TEST_CASE(CutLibppTest, testLocalNTreeWithSpan)
// 			{

// 				{
// 					static const int DIM = 1;
// 					typedef TestTreeWithSpan<DIM> TreeT;
// 					testLocalTree<TreeT, DIM>();
// 				}

// 				{
// 					static const int DIM = 2;
// 					typedef TestTreeWithSpan<DIM> TreeT;
// 					testLocalTree<TreeT, DIM>();
// 				}

// 				{
// 					static const int DIM = 3;
// 					typedef TestTreeWithSpan<DIM> TreeT;
// 					testLocalTree<TreeT, DIM>();
// 				}
// 			}


// #ifdef WITH_MPI
// 			CUTK_TEST_CASE(CutLibppTest, testNTreeWithSpanLookUpTableBuilder)
// 			{
// 				bool verbose = false;
// 							//testing it in R^DIM
// 				{
// 					static const int DIM = 1;
// 					typedef TestTreeWithSpan<DIM> TreeT;
// 					test_lookup_table_builder<TreeT, DIM>(verbose);
// 				}

// 				if(verbose) logger() << "--------------------------------------------------------------------------------" << std::endl;

// 				{
// 					static const int DIM = 2;
// 					typedef TestTreeWithSpan<DIM> TreeT;
// 					test_lookup_table_builder<TreeT, DIM>(verbose);
// 				}

// 				if(verbose) logger() << "--------------------------------------------------------------------------------" << std::endl;

// 				{
// 					static const int DIM = 3;
// 					typedef TestTreeWithSpan<DIM> TreeT;
// 					test_lookup_table_builder<TreeT, DIM>(verbose);
// 				}

// 				if(verbose) logger() << "--------------------------------------------------------------------------------" << std::endl;

// 			}

// 			CUTK_TEST_CASE(CutLibppTest, testNTreeWithSpanExchange)
// 			{
// 				{
// 					static const int DIM = 1;
// 					typedef TestTreeWithSpan<DIM> TreeT;
// 					testExchange<TreeT, DIM>();
// 				}

// 				{
// 					static const int DIM = 2;
// 					typedef TestTreeWithSpan<DIM> TreeT;
// 					testExchange<TreeT, DIM>();
// 				}

// 				{
// 					static const int DIM = 3;
// 					typedef TestTreeWithSpan<DIM> TreeT;
// 					testExchange<TreeT, DIM>();
// 				}
// 			}
// #endif //WITH_MPI



// 		};
// 		CUTK_TEST_SUITE_REGISTRATION(CutLibppTest);
// 	}


	void run_tests()
	{
		std::cout << "test_tree\n" << std::endl;
		// auto tree_ptr = build_test_tree<TestTreeWithSpan<2>, 2>(10);

		test_local_tree<TestTreeWithSpan<2>, 2>(true);
		test_lookup_table_builder<TestTreeWithSpan<2>, 2>(true);
	}
}
