#include "moonolith_test_trees.hpp"
#include "moonolith_synch_lookup_table_builder.hpp"
#include "moonolith_asynch_lookup_table_builder.hpp"
#include "par_moonolith.hpp"

namespace moonolith {

	template<class TreeT, int DIM>
	void test_local_tree(const bool verbose = false)
	{
		typedef typename TreeT::DataType DataT;
		std::shared_ptr<TreeT> tree = build_test_tree<TreeT, DIM>(10);

		tree->refine();

		MakeImmutable<TreeT> mImmutable;
		tree->walk(mImmutable);

		if(verbose) {
			DescribeWithGeom<TreeT> desc(logger() );
			tree->walk(desc);
		}

		std::shared_ptr< CheckCanRefine<TreeT> > check = std::make_shared< CheckCanRefine<TreeT> >();
		tree->apply(check);

		assert(!check->success());


		DataT &d1 = tree->data(0);
		std::shared_ptr< Iterable<DataHandle> > result;
		bool ok = tree->match(d1, result);

		assert(ok);
	}

	template<class TreeT, int DIM>
	void test_lookup_table_builder(const bool verbose = false)
	{
		Communicator world;
		world.barrier();

		std::shared_ptr<TreeT> tree = build_test_tree<TreeT, DIM>(10);

		AsynchLookUpTableBuilder<TreeT> builder;
		// SynchLookUpTableBuilder<TreeT> builder;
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

	template<class TreeT, int DIM>
	void test_exchange()
	{
		typedef typename TreeT::DataType DataT;

		bool print_all_info = false;

		Communicator world;
		world.barrier();

		std::shared_ptr<TreeT> tree = build_test_tree<TreeT, DIM>(50);

		AsynchLookUpTableBuilder<TreeT> builder;
		std::shared_ptr<LookUpTable> table = std::make_shared<LookUpTable>();
		bool ok = builder.build_for(world, *tree, table);

		assert(ok);
		assert( table->check_consistency(world) ); 
		table->compute_statistics(world);
		table->describe_stats(logger() );


		Exchange<TreeT> ex(table, world);
		std::vector< std::vector<DataT> > resources;
		ex.apply(*tree, resources);

		if(print_all_info) {
			world.barrier();

			for(int i = 0; i < world.size(); ++i) {
				if(i == world.rank()) {
					logger()  << "--------------------------------------------------------------------------------" << std::endl;
					for(auto &r : resources) {
						for(auto r1 : r) {
							logger() << r1 << " ";
						}
						logger() << std::endl;
					}

					logger()  << std::flush;
					logger() << "--------------------------------------------------------------------------------" << std::endl;
				}

				world.barrier();
			}

			world.barrier();
		}
	}

	void run_tests()
	{
		std::cout << "test_tree\n" << std::endl;

		{
			static const int DIM = 1;
			typedef TestTree<DIM> TreeT;
			test_local_tree<TreeT, DIM>();
		}

		{
			static const int DIM = 2;
			typedef TestTree<DIM> TreeT;
			test_local_tree<TreeT, DIM>();
		}

		{
			static const int DIM = 3;
			typedef TestTree<DIM> TreeT;
			test_local_tree<TreeT, DIM>();
		}

		{
			static const int DIM = 1;
			typedef TestTreeWithSpan<DIM> TreeT;
			test_lookup_table_builder<TreeT, DIM>();
		}

		{
			static const int DIM = 2;
			typedef TestTreeWithSpan<DIM> TreeT;
			test_lookup_table_builder<TreeT, DIM>();
		}


		{
			static const int DIM = 3;
			typedef TestTreeWithSpan<DIM> TreeT;
			test_lookup_table_builder<TreeT, DIM>();
		}

		{
			static const int DIM = 1;
			typedef TestTreeWithSpan<DIM> TreeT;
			test_exchange<TreeT, DIM>();
		}

		{
			static const int DIM = 2;
			typedef TestTreeWithSpan<DIM> TreeT;
			test_exchange<TreeT, DIM>();
		}

		{
			static const int DIM = 3;
			typedef TestTreeWithSpan<DIM> TreeT;
			test_exchange<TreeT, DIM>();
		}

		// {
		// 	static const int DIM = 4;
		// 	typedef TestTreeWithSpan<DIM> TreeT;
		// 	test_exchange<TreeT, DIM>();
		// }
	}
}

