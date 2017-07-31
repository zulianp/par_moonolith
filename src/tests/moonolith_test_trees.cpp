

#include "moonolith_test_trees.hpp"

// #include "moonolith_AsynchLookUpTableBuilder.hpp"

// using namespace express;

// namespace moonolith {

	void run_tests()
	{

	}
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

// 			template<class TreeT, int DIM>
// 			void testLocalTree(const bool verbose = false)
// 			{
// 				//testing it in R^DIM
// 				typedef typename TreeT::DataType DataT;
// 				cutk::shared_ptr<TreeT> tree = BuildTestTree<TreeT, DIM>(200);
				
// 				tree->refine();
				
// 				MakeImmutable<TreeT> mImmutable;
// 				tree->walk(mImmutable);

// 				if(verbose) {
// 					DescribeWithGeom<TreeT> desc(Express::Instance().logger().os());
// 					tree->walk(desc);
// 				}

// 				// std::cout << "xxxxxxxxxxxxxxxxxxxxxxx" << std::endl;
// 				cutk::shared_ptr< CheckCanRefine<TreeT> > check = cutk::make_shared< CheckCanRefine<TreeT> >();
// 				tree->apply(check);
// 				// std::cout << "xxxxxxxxxxxxxxxxxxxxxxx" << std::endl;

// 				CUTK_TEST_ASSERT(!check->success());


// 				DataT &d1 = tree->getData(0);
// 				cutk::shared_ptr< Iterable<DataHandle> > result;
// 				bool ok = tree->match(d1, result);
// 				CUTK_TEST_ASSERT(ok);
// 			}


// #ifdef WITH_MPI

// 			template<class TreeT, SizeType DIM>
// 			void testLookUpTableBuilder(const bool verbose = false)
// 			{

// 				Communicator world;
// 				world.barrier();

// 				cutk::shared_ptr<TreeT> tree = BuildTestTree<TreeT, DIM>(1000);
// 				// tree->refine();

// 				// MakeImmutable<TreeT> mImmutable;
// 				// tree->walk(mImmutable);


// 				AsynchLookUpTableBuilder<TreeT> builder;
// 				builder.setVerbose(verbose);

// 				cutk::shared_ptr<LookUpTable> table = cutk::make_shared<LookUpTable>();
// 				bool ok = builder.buildFor(world, *tree,  table);
// 				CUTK_TEST_ASSERT( table->checkConsistency(world) );

// 				if(!ok) {
// 					if(world.isAlone()) {
// 						std::cerr << "[Warning] Test needs more than one process" << std::endl; 
// 						return;
// 					} 
// 					std::cerr << "[Error] Something wrong happened" << std::endl; 
// 					return;
// 				}

// 				if(table->isEmpty()) {
// 					std::cout << "[Status] No intersecting subregions in other procs" << std::endl;
// 				}

// 				world.barrier();

// 				if(world.isRoot() && verbose) {
// 					std::cout << "LookUpTable : NodeToProc" << std::endl;
// 				}


// 				if(verbose) {
// 					world.barrier();

// 					for(SizeType i = 0; i < world.size(); ++i) {
// 						if(i == world.rank()) {

// 							Express::Instance().logger().os() << "--------------------------------------------------------------------------------" << std::endl;
// 							tree->memory().computeStatistics();
// 							tree->memory().describe(Express::Instance().logger().os());
// 							table->describe(Express::Instance().logger().os());
// 							Express::Instance().logger().os() << std::flush;
// 							Express::Instance().logger().os() << "--------------------------------------------------------------------------------" << std::endl;
// 						}

// 						world.barrier();
// 					}

// 					world.barrier();
// 				}
// 			}

// 			template<class TreeT, SizeType DIM>
// 			void testExchange()
// 			{
// 				typedef typename TreeT::DataType DataT;

// 				bool printAllInfo = false;

// 				Communicator world;
// 				world.barrier();

// 				cutk::shared_ptr<TreeT> tree = BuildTestTree<TreeT, DIM>(1000);

// 				AsynchLookUpTableBuilder<TreeT> builder;
// 				cutk::shared_ptr<LookUpTable> table = cutk::make_shared<LookUpTable>();
// 				bool ok = builder.buildFor(world, *tree, table);

// 				CUTK_TEST_ASSERT( table->checkConsistency(world) ); 
// 				table->computeStatistics(world);
// 				table->describeStats(Express::Instance().logger().os());
				

// 				//Exchange<TreeT> ex(table, world);
// 				// express::Array< express::Array<DataT, express::Resizable> > resources;
// 				// ex.apply(*tree, resources);

// 				// if(printAllInfo) {
// 				// 	world.barrier();

// 				// 	for(SizeType i = 0; i < world.size(); ++i) {
// 				// 		if(i == world.rank()) {
// 				// 			Express::Instance().logger().os() << "--------------------------------------------------------------------------------" << std::endl;
// 				// 			Express::Instance().logger().os() << resources << std::endl;
// 				// 			Express::Instance().logger().os() << std::flush;
// 				// 			Express::Instance().logger().os()<< "--------------------------------------------------------------------------------" << std::endl;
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
// 					testLookUpTableBuilder<TreeT, DIM>(verbose);
// 				}

// 				if(verbose) Express::Instance().logger().os()<< "--------------------------------------------------------------------------------" << std::endl;

// 				{
// 					static const int DIM = 2;
// 					typedef TestTree<DIM> TreeT;
// 					testLookUpTableBuilder<TreeT, DIM>();
// 				}

// 				if(verbose) Express::Instance().logger().os()<< "--------------------------------------------------------------------------------" << std::endl;

// 				{
// 					static const int DIM = 3;
// 					typedef TestTree<DIM> TreeT;
// 					testLookUpTableBuilder<TreeT, DIM>(verbose);
// 				}

// 				if(verbose) Express::Instance().logger().os()<< "--------------------------------------------------------------------------------" << std::endl;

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
// 					testLookUpTableBuilder<TreeT, DIM>(verbose);
// 				}

// 				if(verbose) Express::Instance().logger().os()<< "--------------------------------------------------------------------------------" << std::endl;

// 				{
// 					static const int DIM = 2;
// 					typedef TestTreeWithSpan<DIM> TreeT;
// 					testLookUpTableBuilder<TreeT, DIM>(verbose);
// 				}

// 				if(verbose) Express::Instance().logger().os()<< "--------------------------------------------------------------------------------" << std::endl;

// 				{
// 					static const int DIM = 3;
// 					typedef TestTreeWithSpan<DIM> TreeT;
// 					testLookUpTableBuilder<TreeT, DIM>(verbose);
// 				}

// 				if(verbose) Express::Instance().logger().os()<< "--------------------------------------------------------------------------------" << std::endl;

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
// }
