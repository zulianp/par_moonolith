#ifndef MOONOLITH_ONE_MASTER_ONE_SLAVE_ALGORITHM_HPP
#define MOONOLITH_ONE_MASTER_ONE_SLAVE_ALGORITHM_HPP

#include "moonolith_communicator.hpp"
#include "moonolith_collection_traits.hpp"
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
// #include "moonolith_test_trees.hpp"
#include "moonolith_make_unique.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_check_stream.hpp"
#include "par_moonolith.hpp"

#include <map>
#include <algorithm>
#include <cassert>
#include <numeric>

namespace moonolith {

    template<Integer Dimension_, class Collection>
    class OneMasterOneSlaveAlgorithm {
    public:
        typedef moonolith::AABBWithKDOPSpan<Dimension_, double> Bound;
        using CM = moonolith::CollectionManager<Collection>;
        using Elem = typename CM::Elem;

        class Adapter : public Serializable, public Describable {
        public:
            using Elem = typename CollectionManager<Collection>::Elem;

            const Collection * collection_;
            Integer element_handle_, handle_;
            Integer tag_;
            Bound bound_;
            
            Adapter(
                const Collection * collection,
                const Integer element_handle,
                const Integer handle,
                const Integer tag,
                const double blow_up
            )
            : collection_(collection), element_handle_(element_handle), handle_(handle), tag_(tag)
            {
                assert(collection);
                CM::fill_bound(*collection, element_handle, bound_, blow_up);
            }

            Adapter()
            : collection_(nullptr), element_handle_(-1), tag_(-1)
            {}

            const Bound &bound() const
            {
                return bound_;
            }

            Bound &bound()
            {
                return bound_;
            }

            Collection &collection()
            {
                assert(collection_);
                return *collection_;
            }

            const Collection &collection() const
            {
                assert(collection_);
                return *collection_;
            }

            void apply_read_write(Stream &stream) override
            {
                stream & element_handle_;
                stream & handle_;
                stream & bound_;
            }

            void describe(std::ostream &os) const override
            {
                bound_.describe(os);
            }

            inline Integer element_handle() const
            {
                return element_handle_;
            }

            inline Integer handle() const
            {
                return handle_;
            }

            inline void set_element_handle(const Integer element_handle)
            {
                element_handle_ = element_handle;
            }

            inline Integer tag() const
            {
                return tag_;
            }

            const Elem &elem() const
            {
                assert(collection_);
                return CollectionManager<Collection>::elem(*collection_, element_handle_);
            }
        };

        struct Traits {
            enum {
                Dimension = Dimension_
            };

            typedef moonolith::AABBWithKDOPSpan<Dimension, double> Bound;
            typedef Adapter DataType;
        };

        class OneMasterOneSlaveTree : public Tree< Traits > {
        public:

            static std::shared_ptr<OneMasterOneSlaveTree> New(const std::shared_ptr<Predicate> &pred)
            {
                std::shared_ptr<OneMasterOneSlaveTree> ret = std::make_shared<OneMasterOneSlaveTree>();
                // std::shared_ptr< NTreeWithSpanMutatorFactory<OneMasterOneSlaveTree> > factory = std::make_shared< NTreeWithSpanMutatorFactory<OneMasterOneSlaveTree> >();
                std::shared_ptr< NTreeWithTagsMutatorFactory<OneMasterOneSlaveTree> > factory = std::make_shared< NTreeWithTagsMutatorFactory<OneMasterOneSlaveTree> >(pred);
                
                factory->set_refine_params(20, 6);
                ret->set_mutator_factory(factory);
                return ret;
            }

            OneMasterOneSlaveTree()
            {}
        };

        using DataContainer = typename OneMasterOneSlaveTree::DataContainer;

        class MasterAndSlaveCollections {
        public:
            std::shared_ptr<CM> cm;
            std::shared_ptr<const Collection> collections[2];
            Storage<long> selections[2];

            MasterAndSlaveCollections(const std::shared_ptr<CM> &cm) : cm(cm) {}
            MasterAndSlaveCollections(
                const std::shared_ptr<CM> &cm,
                const std::shared_ptr<const Collection> &master,
                const std::shared_ptr<const Collection> &slave)
            : cm(cm)
            {
                collections[0] = master;
                collections[1] = slave;
            }

            template<class Iterator>
            void serialize(const Iterator &begin, const Iterator &end, OutputStream &os)
            {
                selections[0].clear();
                selections[1].clear();

                bool has_master = static_cast<bool>(collections[0]);
                bool has_slave  = static_cast<bool>(collections[1]);

                auto n_master_elems = 0;

                if(has_master) {
                    n_master_elems = CM::n_elements(*collections[0]);
                }

                bool met_slave_selection = false;
                for(Iterator it = begin; it != end; ++it) {
                    int index = *it;

                    if(collections[0] && index >= n_master_elems) {
                        index -= n_master_elems;
                        selections[1].push_back(index);
                    } else if(!collections[0]) {
                        met_slave_selection = true;
                        selections[1].push_back(index);
                    } else {
                        assert(!met_slave_selection);
                        assert(index < n_master_elems);
                        selections[0].push_back(index);
                    }
                }

                has_master = !selections[0].empty();
                has_slave  = !selections[1].empty();


                ////// WRITE
                os << has_master << has_slave;

                if(has_master) {
                    cm->serialize(*collections[0], std::begin(selections[0]), std::end(selections[0]), os);
                }

                if(has_slave) {
                    cm->serialize(*collections[1], std::begin(selections[1]), std::end(selections[1]), os);
                }
            }

            void build(InputStream &is)
            {
                bool has_master = false, has_slave = false;

                ////// READ
                is >> has_master >> has_slave;

                if(has_master) {
                    collections[0] = cm->build(is);
                }

                if(has_slave) {
                    collections[1] = cm->build(is);
                }
            }
        };

    class SerializerDeserializer {
    public:
        
        SerializerDeserializer(
               const Communicator &comm,
               const std::shared_ptr<MasterAndSlaveCollections> &local_collections_in,
               const double blow_up)
               : comm(comm),
               cm(local_collections_in->cm),
               blow_up(blow_up),
               local_collections(local_collections_in)
               {}

               Communicator comm;
               std::shared_ptr<CollectionManager<Collection>> cm;
               double blow_up;
               std::shared_ptr<MasterAndSlaveCollections> local_collections;
               std::map<long, std::shared_ptr<MasterAndSlaveCollections> > collections;
               std::map<long, std::vector<std::shared_ptr<MasterAndSlaveCollections> > > migrated_collections;

               void read(
                   const long ownerrank,
                   const long senderrank,
                   bool is_forwarding, DataContainer &data,
                   InputStream &in
                   ) {

                   CHECK_STREAM_READ_BEGIN("serialize_deserialize", in);

                   auto ms_collection = std::make_shared<MasterAndSlaveCollections>(cm);
                   ms_collection->build(in);

                   if (!is_forwarding) {
                       assert(!collections[ownerrank]);
                       collections[ownerrank] = ms_collection;
                   } else {
                       migrated_collections[ownerrank].push_back(ms_collection);
                   }

                   Integer n_new_adapters = 0;
                   for(auto s : ms_collection->collections) {
                        if(s) {
                            n_new_adapters += CM::n_elements(*s);
                        }
                   }

                   data.reserve(data.size() + n_new_adapters);

                   int space_num = 0;

                   Integer idx = 0;
                   for(auto s : ms_collection->collections) {
                       if(s) {
                           auto e_begin = CM::elements_begin(*s);
                           auto e_end   = CM::elements_end(*s);

                           //!!! libmesh might create problems in this context
                           for (auto it = e_begin; it != e_end; ++it) {
                                auto tag = cm->tag(*s, it);
                                
                                //auto mode just return -1
                                if(tag < 0) {
                                    tag = space_num;
                                }

                                data.push_back(Adapter(&(*s), cm->handle(*s, it), idx++, tag, blow_up));
                           }
                       }

                       ++space_num;
                   }

                   CHECK_STREAM_READ_END("serialize_deserialize", in);
               }

               void write(
                   const long ownerrank, const long recvrank,
                   const std::vector<long>::const_iterator &begin,
                   const std::vector<long>::const_iterator &end,
                   const DataContainer &data,
                   OutputStream &out) {

                   CHECK_STREAM_WRITE_BEGIN("serialize_deserialize", out);

                   if (ownerrank == comm.rank()) {
                       local_collections->serialize(begin, end, out);
                   } else {
                       auto it = collections.find(ownerrank);
                       assert(it != collections.end());
                       assert(std::distance(begin, end) > 0);
                       it->second->serialize(begin, end, out);
                   }

                   CHECK_STREAM_WRITE_END("serialize_deserialize", out);
               }
        };

        void add_master_and_slave_pairing(const Integer master, const Integer slave)
        {
            predicate->add(master, slave);
        }

        void add_elem(const Adapter &a)
        {
            (*tree) += a;
        }

        void add_elem(const Collection * collection,
                      const Integer element_handle,
                      const Integer handle,
                      const Integer tag,
                      const double blow_up)
        {
            (*tree) += Adapter(collection, element_handle, handle, tag, blow_up);
        }

        bool compute(const std::function<bool(const Adapter &, const Adapter &)> &f)
        {
            SerializerDeserializer serializer_deserializer(comm, local_collections, blow_up);

            auto read = [&serializer_deserializer] (
                const long ownerrank,
                const long senderrank,
                bool is_forwarding, DataContainer &data,
                InputStream &in
                ) {

                serializer_deserializer.read(ownerrank, senderrank, is_forwarding, data, in);
            };

            auto write = [&serializer_deserializer] (
                const long ownerrank, const long recvrank,
                const std::vector<long>::const_iterator &begin,
                const std::vector<long>::const_iterator &end,
                const DataContainer &data,
                OutputStream &out
                ) {

                serializer_deserializer.write(ownerrank, recvrank, begin, end, data, out);
            };

            Integer found_matches = 0, false_positives = 0;

            auto fun = [&](Adapter &master, Adapter &slave) -> bool {
                if(f(master, slave)) {
                    found_matches++;
                    return true;
                } else {
                    false_positives++;
                    return false;
                }
            };

            moonolith::search_and_compute(
                comm,
                tree,
                predicate,
                read,
                write,
                fun,
                settings
            );

            logger() << "candidates: " << (found_matches + false_positives) << " matches: " << found_matches << " false positives: " << false_positives << std::endl;
            return found_matches > 0;
        }   

        bool init(
            const Collection &master,
            const Collection &slave,
            const std::vector<std::pair<int, int>> &master_slave_tags, 
            const double blow_up)
        {
            for(const auto &mst : master_slave_tags) {
                add_master_and_slave_pairing(mst.first, mst.second);
            }

            local_collections = std::make_shared<MasterAndSlaveCollections>(cm, make_ref(master), make_ref(slave));

            auto master_end   = cm->elements_end(master);
            auto master_begin = cm->elements_begin(master);

            tree->reserve(cm->n_elements(master) + cm->n_elements(slave));
            
            Integer idx = 0;
            for(auto it = master_begin; it != master_end; ++it, ++idx) {
                if(cm->skip(master, it)) continue;
                
                const auto tag = cm->tag(master, it);
                if(predicate->select(tag)) {
                    add_elem(&master, cm->handle(master, it), idx, tag, blow_up);
                }

            }

            auto slave_begin = cm->elements_begin(slave);
            auto slave_end   = cm->elements_end(slave);

            auto offset = cm->n_elements(master);
            
            for(auto it = slave_begin; it != slave_end; ++it, ++idx) {
                if(cm->skip(slave, it)) continue;

                const auto tag = cm->tag(slave, it);
                if(predicate->select(tag)) {
                    add_elem(&slave, cm->handle(slave, it), idx, tag, blow_up);
                }
            }

            //////////////////////////////////////////////////////
            //////////////////////////////////////////////////////

            tree->root()->bound().static_bound().enlarge(1e-8);
        }

        bool init_simple(const Collection &master, const Collection &slave, const double blow_up)
        {
            local_collections = std::make_shared<MasterAndSlaveCollections>(cm, make_ref(master), make_ref(slave));

            auto master_end   = cm->elements_end(master);
            auto master_begin = cm->elements_begin(master);

            add_master_and_slave_pairing(0, 1);

            tree->reserve(cm->n_elements(master) + cm->n_elements(slave));
            
            Integer idx = 0;
            for(auto it = master_begin; it != master_end; ++it, ++idx) {
                if(cm->skip(master, it)) continue;
                
                add_elem(&master, cm->handle(master, it), idx, 0, blow_up);
            }

            auto slave_begin = cm->elements_begin(slave);
            auto slave_end   = cm->elements_end(slave);

            auto offset = cm->n_elements(master);
            
            for(auto it = slave_begin; it != slave_end; ++it, ++idx) {
                if(cm->skip(slave, it)) continue;

                add_elem(&slave, cm->handle(slave, it), idx, 1, blow_up);
            }

            //////////////////////////////////////////////////////
            //////////////////////////////////////////////////////

            tree->root()->bound().static_bound().enlarge(1e-8);
            return false;
        }

        OneMasterOneSlaveAlgorithm(
            Communicator &comm,
            const std::shared_ptr<CollectionManager<Collection>> &cm,
            const SearchSettings &settings = SearchSettings())
        : comm(comm), predicate(std::make_shared<moonolith::MasterAndSlave>()), cm(cm), settings(settings), blow_up(0.)
        {
            tree = OneMasterOneSlaveTree::New(predicate);
        }

    private:
        Communicator comm;
        std::shared_ptr<OneMasterOneSlaveTree> tree;
        std::shared_ptr<moonolith::MasterAndSlave> predicate;
        std::shared_ptr<LookUpTable> table;
        std::shared_ptr<MasterAndSlaveCollections> local_collections;
        std::vector< std::set<Integer> > candidates;
        std::shared_ptr<CollectionManager<Collection>> cm;
        SearchSettings settings;
        double blow_up;


        bool build_look_up_table()
        {
            table = std::make_shared<LookUpTable>();
            AsynchLookUpTableBuilder<OneMasterOneSlaveTree> builder;
            
            if(!builder.build_for(comm, *tree, table)) {
                return false;
            }

            assert( table->check_consistency(comm) );
            return true;
        }

    };
}

#endif //MOONOLITH_ONE_MASTER_ONE_SLAVE_ALGORITHM_HPP
