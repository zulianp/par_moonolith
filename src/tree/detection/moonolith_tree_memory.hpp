#ifndef MOONOLITH_TREE_MEMORY_HPP
#define MOONOLITH_TREE_MEMORY_HPP

// #include "moonolith_node.hpp"
// #include "moonolith_branch.hpp"
// #include "moonolith_root.hpp"
// #include "moonolith_leaf.hpp"

#include "moonolith_forward_declarations.hpp"
#include "moonolith_synched_describable.hpp"

#include <vector>
#include <memory>

namespace cutlibpp {

	class TreeStats : public cutk::Describable {
	public:
		void clear()
		{
			n_levels_ = 0;
			n_pointers = 0;
			avg_n_pointers = 0;
			data_redundancy = 0;
			data_node_ratio = 0;
		}

		Integer n_levels() const
		{
			return n_levels_;
		}

		void set_n_levels(const Integer n_levels)
		{
			n_levels_ = n_levels;
		}

		void describe(std::ostream &os) const
		{
			os << "n_levels: " << n_levels_ << "\n";
			os << "n_pointers: " << n_pointers << "\n";
			os << "avg_n_pointers: " << avg_n_pointers << "\n";
			os << "data_redundancy: " << data_redundancy << "\n";
			os << "data_node_ratio: " << data_node_ratio << "\n";
		}

		TreeStats()
		{
			clear();
		}

		Integer n_pointers;
		float avg_n_pointers, data_redundancy, data_node_ratio;

	private:
		Integer n_levels_;
	};


	template<class Traits>
	class TreeMemory : public moonolith::SynchedDescribable {
	public:
		typedef typename Traits::DataType DataType;
		
		typedef cutlibpp::Node<Traits> Node;
		typedef cutlibpp::Branch<Traits> Branch;
		typedef cutlibpp::Leaf<Traits> Leaf;
		typedef cutlibpp::Root<Traits> Root;
		typedef std::shared_ptr<Node> NodePtr;
		
		typedef std::vector<DataType> DataContainer;
		typedef std::vector<NodePtr> NodeContainer;
		typedef std::vector<Integer> IntArray;

		inline std::shared_ptr<Branch> new_branch()
		{
			return std::make_shared<Branch>();
		}

		inline std::shared_ptr<Leaf> new_leaf()
		{
			return std::make_shared<Leaf>();
		}

		inline std::shared_ptr<Root> newRoot()
		{
			return std::make_shared<Root>();
		}

		std::shared_ptr<Leaf> new_leaf_for(const Branch &parent)
		{
			using moonolith::Math;
			std::shared_ptr<Leaf> l = new_leaf();
			l->set_level(parent.level() + 1);
			add_node(l);
			l->set_parent(parent.getHandle());
			stats_.set_n_levels( Math<Integer>::Max( l->level(), stats_.n_levels() ) );
			return l;
		}

		inline std::shared_ptr<Branch> new_branch_from(const Leaf &leaf)
		{
			std::shared_ptr<Branch> b = new_branch();
			b->copy_meta_state(leaf);
			return b;
		}

		TreeStats &stats()
		{
			return stats_;
		}

		const TreeStats &stats() const
		{
			return stats_;
		}


		const std::shared_ptr< MutatorFactory<Traits> > &mutator_factory() const
		{
			return mutator_factory_;
		}

		inline DataContainer &data()
		{
			return _data;
		}

		inline const DataContainer &data() const
		{
			return _data;
		}

		inline NodeContainer &nodes()
		{
			return _nodes;
		}

		inline DataType &data(const DataHandle &handle) 
		{
			return _data[handle];
		}

		inline const DataType &data(const DataHandle &handle) const
		{
			return _data[handle];
		}

		inline DataHandle add_data(const DataType &data)
		{
			const DataHandle handle = data_.size();
			data_.push_back(data);
			return handle;
		}

		inline const NodePtr &node(const NodeHandle &handle) const
		{
			return _nodes[handle];
		}

		inline void set_node(const NodeHandle &handle, const NodePtr &node)
		{
			_nodes[handle] = node;
		}

		inline NodeHandle add_node(const NodePtr &node)
		{
			const NodeHandle handle = nodes_.size();
			node->set_handle(handle);
			nodes_.push_back(node);
			return handle;
		}

		template<typename Functor>
		void each(const NodeHandle &handle, Functor fun)
		{
			NodePtr node = node(handle);
			for(auto it = node->data_begin(); it != node->data_end(); ++it) {
				fun(*it, data(*it));
			}
		}


		inline void reserve(const Integer n_data)
		{
			data_.reserve(n_data);
		}


		void clear()
		{
			data_.clear();
			nodes_.clear();
			stats_.clear();
			init();
		}

		inline void set_mutator_factory(const std::shared_ptr< MutatorFactory<Traits> > &mutator_factory)
		{
			mutator_factory_ = mutator_factory;
		}

		TreeMemory() {
			init();
		}
		virtual ~TreeMemory() {}


		void describe(std::ostream &os) const
		{
			os << "TreeMemory\n";
			os << "|Data|: " << data_.size() << "\n";
			os << "|Nodes|: " << nodes_.size() << "\n";
			stats_.describe(os);
		}

		inline Integer n_data() const
		{
			return data_.size();
		}

		inline Integer n_nodes() const
		{
			return nodes_.size();
		}

		void compute_statistics()
		{
			Integer n_nodes = nodes_.size();
			stats_.n_pointers = 0;
			for(Integer i = 0; i < n_nodes; ++i) {
				stats_.n_pointers += _nodes[i]->size();
			}

			stats_.avg_n_pointers = stats_.n_pointers/float(n_nodes);
			stats_.data_redundancy = stats_.n_pointers/float(data_.size());
			stats_.data_node_ratio = data_.size()/float(nodes_.size());
		}


		IntArray &linear_index()
		{
			return linear_index_;
		}

		const IntArray &linear_index() const
		{
			return linear_index_;
		}

		void synchronize(moonolith::Communicator &comm)
		{	
			Integer n_levels = stats_.n_levels();
			comm.allReduce(&n_levels, 1, moonolith::MPIMax());
			stats_.set_n_levels(n_levels);
		}

	private:
		DataContainer data_;
		NodeContainer nodes_;

		std::shared_ptr< MutatorFactory<Traits> > mutator_factory_;
		TreeStats stats_;
		IntArray linear_index_;

		void init()
		{
			nodes_.resize(1);
			nodes_[0] = newRoot();
		}
	};
}

#endif //MOONOLITH_TREE_MEMORY_HPP
