#include "moonolith_mars_test.hpp"
#include "mars.hpp"


#include "moonolith_tree.hpp"
#include "moonolith_n_tree_mutator_factory.hpp"
#include "moonolith_describe.hpp"
#include "moonolith_lookup_table_builder.hpp"
#include "moonolith_n_tree_bound_synchronize.hpp"
#include "moonolith_check_can_refine.hpp"
#include "moonolith_exchange.hpp"
#include "moonolith_n_tree_with_span_mutator_factory.hpp"
#include "moonolith_n_tree_with_tags_mutator_factory.hpp"
#include "moonolith_aabb.hpp"
#include "moonolith_bounding_volume_with_span.hpp"
#include "moonolith_asynch_lookup_table_builder.hpp"
#include "moonolith_test_trees.hpp"
#include "moonolith_make_unique.hpp"

#include <map>
#include <algorithm>
#include <cassert>
#include <numeric>

namespace moonolith {


	template<class Mesh>
	class MeshTraits {};


	template<Integer Dim, Integer ManifoldDim>
	class MeshTraits< mars::Mesh<Dim, ManifoldDim> > {
	public:
		using Elem     = mars::Simplex<Dim, ManifoldDim>;
		using SideElem = mars::Simplex<Dim, ManifoldDim-1>; 
		using Mesh = mars::Mesh<Dim, ManifoldDim>;
		using Point = typename Mesh::Point;

		static Elem &elem(const Mesh &mesh, const Integer handle) 
		{
			return mesh.elem(handle);
		}

		static Integer tag(const Mesh &mesh, const Integer handle)
		{
			return -1;
		}

		static Integer n_elements(const Mesh &mesh)
		{
			return mesh.n_elements();
		}

		static Integer elements_begin(const Mesh &mesh)
		{
			return 0;
		}

		static Integer elements_end(const Mesh &mesh)
		{
			return mesh.n_elements();
		}

		static Integer handle(const Mesh &mesh, const Integer element_index)
		{
			return element_index;
		}

		template<class Bound>
		static void fill_bound(const Mesh &mesh, const Integer handle, Bound &bound)
		{
			const auto &e = mesh.elem(handle);

			for(const auto &n : e.nodes) {
				bound += mesh.point(n).values;
			}
		}

		template<class Iterator>
		static void serialize(const Mesh &mesh, const Iterator &begin, const Iterator &end, OutputStream &os)
		{
			Integer n_elements = std::distance(begin, end);

			os << n_elements;

			std::vector<Integer> node_index(mesh.n_nodes(), 0);

			for(auto it = begin; it != end; ++it) {
				for(auto n : mesh.elem(*it).nodes) {
					node_index[n] = 1;
				}
			}

			Integer n_nodes = std::accumulate(std::begin(node_index), std::end(node_index), 0);
			std::partial_sum(std::begin(node_index), std::end(node_index), std::begin(node_index), std::plus<Integer>());

			os << n_nodes;

			// logger() << "outgoing: " << n_elements << ", " << n_nodes << std::endl;

			std::for_each(std::begin(node_index), std::end(node_index), [](Integer &v) {
				v -= 1;
			});

			//write points
			for(Integer i = 0; i < mesh.n_nodes(); ++i) {
				if(node_index[i] >= 0) {
					const auto &p = mesh.point(i);
					
					for(Integer d = 0; d < Dim; ++d) {
						os << p[d];
					}
				}
			}

			//write element connectivity
			for(auto it = begin; it != end; ++it) {
				for(auto n : mesh.elem(*it).nodes) {
					assert(node_index[n] >= 0);
					os << node_index[n];
				}
			}
		}

		static std::unique_ptr<Mesh> build(InputStream &is)
		{
			static const int NXE = ManifoldDim+1;

			auto m = moonolith::make_unique<Mesh>();

			Integer n_elements, n_nodes;
			is >> n_elements;
			is >> n_nodes;

			// logger() << "incoming: " << n_elements << ", " << n_nodes << std::endl;

			m->reserve(n_elements, n_nodes);

			Point p;
			for(Integer i = 0; i < n_nodes; ++i) {
				for(Integer d = 0; d < Dim; ++d) {
					is >> p[d];
				}

				m->add_point(p);
			}

			Elem elem;
			for(Integer i = 0; i < n_elements; ++i) {
				for(auto &n : elem.nodes) {
					is >> n;
				}

				m->add_elem(elem);
			}

			return m;
		}

	};


	template<Integer Dimension_, class Mesh>
	class SlaveBasedAlgorithm {
	public:
		typedef moonolith::AABBWithKDOPSpan<Dimension_, double> Bound;
		using MT = moonolith::MeshTraits<Mesh>;

		class Adapter : public Serializable, public Describable {
		public:
			using Elem = typename MeshTraits<Mesh>::Elem;

			Mesh * mesh_;
			Integer handle_;
			Integer tag_;
			Bound bound_;
			
			Adapter(
				Mesh * mesh,
				const Integer handle,
				const Integer tag
			)
			: mesh_(mesh), handle_(handle), tag_(tag)
			{
				assert(mesh);
				MT::fill_bound(*mesh, handle, bound_);
			}

			Adapter()
			: mesh_(nullptr), handle_(-1), tag_(-1)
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

			void describe(std::ostream &os) const override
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
				return tag_;
			}

			Elem &elem()
			{
				assert(mesh_);
				return MeshTraits<Mesh>::elem(*mesh_, handle_);
			}
		};

		struct SlaveBasedTraits {
			enum {
				Dimension = Dimension_
			};

			typedef moonolith::AABBWithKDOPSpan<Dimension, double> Bound;
			typedef Adapter DataType;
		};

		class SlaveBasedTree : public Tree< SlaveBasedTraits > {
		public:

			typedef SlaveBasedTraits Traits;

			static std::shared_ptr<SlaveBasedTree> New(const std::shared_ptr<Predicate> &pred)
			{
				std::shared_ptr<SlaveBasedTree> ret = std::make_shared<SlaveBasedTree>();
				// std::shared_ptr< NTreeWithSpanMutatorFactory<SlaveBasedTree> > factory = std::make_shared< NTreeWithSpanMutatorFactory<SlaveBasedTree> >();
				std::shared_ptr< NTreeWithTagsMutatorFactory<SlaveBasedTree> > factory = std::make_shared< NTreeWithTagsMutatorFactory<SlaveBasedTree> >(pred);
				
				factory->set_refine_params(20, 6);
				ret->set_mutator_factory(factory);
				return ret;
			}

			SlaveBasedTree()
			{}
		};

		void add_master_and_slave_pairing(const Integer master, const Integer slave)
		{
			predicate->add(master, slave);
		}

		void add_elem(const Adapter &a)
		{
			(*tree) += a;
		}

		void add_elem(Mesh * mesh,
				     const Integer handle,
				     const Integer tag)
		{
			(*tree) += Adapter(mesh, handle, tag);
		}

		bool init_simple(Mesh &master, Mesh &slave)
		{
			auto master_end   = MT::elements_end(master);
			auto master_begin = MT::elements_begin(master);

			add_master_and_slave_pairing(0, 1);
			
			for(auto it = master_begin; it != master_end; ++it) {
				add_elem(&master, MT::handle(master, it), 0);
			}

			auto slave_end   = MT::elements_end(slave);
			auto slave_begin = MT::elements_begin(slave);

			for(auto it = slave_begin; it != slave_end; ++it) {
				add_elem(&slave, MT::handle(slave, it), 1);
			}


			//////////////////////////////////////////////////////
			//////////////////////////////////////////////////////

			tree->root()->bound().static_bound().enlarge(1e-8);

			build_look_up_table();

			std::vector<std::vector<Integer>> outgoing( comm.size() );

			for(std::size_t d = 0; d < table->data_2_proc().size(); ++d) {
				const auto &data = tree->data(DataHandle(d));
				
				for(auto r : table->data_2_proc()[d]) {
					if(r == comm.rank()) continue;

					if( predicate->is_master(data.tag()) ) {
						auto master_id = data.handle();
						outgoing[r].push_back(master_id);
					}
				}
			}

			std::vector<ByteInputBuffer>  recv_buffers(comm.size());
			std::vector<ByteOutputBuffer> send_buffers(comm.size());

			for(Integer i = 0; i < comm.size(); ++i) {
				const auto &out_i = outgoing[i];
				if(out_i.empty()) continue;
				MT::serialize(master, std::begin(out_i), std::end(out_i), send_buffers[i]);
			}


			const Integer n_connections = comm.i_send_recv_all(send_buffers, recv_buffers);

			std::map<Integer, std::unique_ptr<Mesh>> remote_meshes;

			for(Integer i = 0; i < n_connections; ++i) {
				Integer rank, index;
				while (!comm.test_recv_any( &rank, &index )) {}
				ByteInputStream &is = recv_buffers[rank];
				auto &remote_master = *(remote_meshes[rank] = MT::build(is));
				
				//add remote elements to local tree
				auto remote_master_end   = MT::elements_end(remote_master);
				auto remote_master_begin = MT::elements_begin(remote_master);


				for(auto it = remote_master_begin; it != remote_master_end; ++it) {
					add_elem(&remote_master, MT::handle(remote_master, it), 0);
				}
			}

			comm.wait_all();

			//refine tree where necessary
		    tree->refine();
		    std::vector< std::set<Integer> > candidates(tree->memory().n_data());

		    Integer n_candidates = 0;
		    Integer n_isect_candidates = 0;
		    
		    for (auto node_ptr : tree->memory().nodes()) {
		        //must compute intersection for related data
		        if (node_ptr->has_data() 
		        	&& 
		        	predicate->tags_are_related(
		        		node_ptr->tags().begin(), node_ptr->tags().end(),
						node_ptr->tags().begin(), node_ptr->tags().end())
		        	) {

		        	//find intersections
		        	for(auto it = node_ptr->data_begin(); it != node_ptr->data_end(); ++it) {
		        		auto &d = tree->data(*it);
		        		
		        		for(auto it_other = it + 1; it_other != node_ptr->data_end(); ++it_other) {
		        			auto &d_other = tree->data(*it_other);

	        				if(d.bound().intersects(d_other.bound())) {
	        					++n_isect_candidates;
	        					
	        					if(predicate->are_master_and_slave(d.tag(), d_other.tag())) {
	        						candidates[*it_other].insert(*it);
	        						++n_candidates;
	        					} else if(predicate->are_master_and_slave(d_other.tag(), d.tag())) {
	        						candidates[*it].insert(*it_other);
	        						++n_candidates;
	        					}

	        				}
		        		}
		        	}
		        }
		    }

		    for(Integer i = 0; i < tree->memory().n_data(); ++i) {
		    	if(candidates[i].empty()) continue;

		    	logger() << tree->data(i).handle() << " -> ";

		    	for(auto c : candidates[i]) {
		    		logger() << tree->data(c).handle() << " ";
		    	}

		    	logger() << std::endl;
		    }

			return false;
		}

		SlaveBasedAlgorithm(Communicator &comm)
		: comm(comm), predicate(std::make_shared<moonolith::MasterAndSlave>())
		{
			tree = SlaveBasedTree::New(predicate);
		}

	private:
		Communicator comm;
		std::shared_ptr<SlaveBasedTree> tree;
		std::shared_ptr<moonolith::MasterAndSlave> predicate;
		std::shared_ptr<LookUpTable> table;

		bool build_look_up_table()
		{
			table = std::make_shared<LookUpTable>();

			AsynchLookUpTableBuilder<SlaveBasedTree> builder;
			
			if(!builder.build_for(comm, *tree, table)) {
				return false;
			}

			assert( table->check_consistency(comm) );
			return true;
		}

	};

	void run_mars_test()
	{
		mars::Mesh2 mesh_master(true);
		read_mesh("../src/external/mars/data/square_2.MFEM", mesh_master);
		// mesh_master.describe(logger());


		mars::Mesh2 mesh_slave(true);
		read_mesh("../src/external/mars/data/square_2.MFEM", mesh_slave);
		mars::Bisection<mars::Mesh2> b(mesh_slave);
		b.uniform_refine(2);
		mesh_slave.clean_up();
		// mesh_slave.describe(logger());


		Communicator comm;
		SlaveBasedAlgorithm<2, mars::Mesh2> algo(comm);

		algo.init_simple(
			mesh_master,
			mesh_slave
		);
	}

}
