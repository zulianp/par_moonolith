#ifndef MOONOLITH_SINGLE_COLLECTION_ONE_MASTER_ONE_SLAVE_ALGORITHM_HPP
#define MOONOLITH_SINGLE_COLLECTION_ONE_MASTER_ONE_SLAVE_ALGORITHM_HPP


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
#include "moonolith_test_trees.hpp"
#include "moonolith_make_unique.hpp"
#include "moonolith_polygon.hpp"
#include "moonolith_check_stream.hpp"
#include "par_moonolith.hpp"
#include "moonolith_predicate.hpp"

#include <map>
#include <algorithm>
#include <cassert>
#include <numeric>

namespace moonolith {

    template<Integer Dimension_, class Collection>
    class SingleCollectionOneMasterOneSlaveAlgorithm {
    public:
        typedef moonolith::AABBWithKDOPSpan<Dimension_, double> Bound;
        using CM = moonolith::CollectionManager<Collection>;
        using Elem = typename CM::Elem;

        class Adapter : public Serializable, public Describable {
        public:
            using Elem = typename CollectionManager<Collection>::Elem;

            const Collection * collection_;
            Integer handle_;
            Integer tag_;
            Bound bound_;
            
            Adapter(
                const Collection * collection,
                const Integer handle,
                const Integer tag,
                const double blow_up
            )
            : collection_(collection), handle_(handle), tag_(tag)
            {
                assert(collection);
                CM::fill_bound(*collection, handle_, bound_, blow_up);
            }

            Adapter()
            : collection_(nullptr), handle_(-1), tag_(-1)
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

            inline Integer tag() const
            {
                return tag_;
            }

            const Elem &elem() const
            {
                assert(collection_);
                return CollectionManager<Collection>::elem(*collection_, handle_);
            }
        };

        struct Traits {
            enum {
                Dimension = Dimension_
            };

            typedef moonolith::AABBWithKDOPSpan<Dimension, double> Bound;
            typedef Adapter DataType;
        };

        class SingleCollectionTree : public Tree< Traits > {
        public:

            static std::shared_ptr<SingleCollectionTree> New(const std::shared_ptr<Predicate> &pred)
            {
                std::shared_ptr<SingleCollectionTree> ret = std::make_shared<SingleCollectionTree>();
                // std::shared_ptr< NTreeWithSpanMutatorFactory<SingleCollectionTree> > factory = std::make_shared< NTreeWithSpanMutatorFactory<SingleCollectionTree> >();
                std::shared_ptr< NTreeWithTagsMutatorFactory<SingleCollectionTree> > factory = std::make_shared< NTreeWithTagsMutatorFactory<SingleCollectionTree> >(pred);
                
                factory->set_refine_params(20, 6);
                ret->set_mutator_factory(factory);
                return ret;
            }

            SingleCollectionTree()
            {}
        };

        using DataContainer = typename SingleCollectionTree::DataContainer;


    class SerializerDeserializer {
    public:
        
        SerializerDeserializer(
               const Communicator &comm,
               const std::shared_ptr<CollectionManager<Collection>> &cm,
               const std::shared_ptr<const Collection> &local_collection,
               const double blow_up)
               : comm(comm),
               cm(cm),
               blow_up(blow_up),
               local_collection(local_collection)
               {}

               Communicator comm;
               std::shared_ptr<CollectionManager<Collection>> cm;
               double blow_up;
               std::shared_ptr<const Collection> local_collection;
               std::map<long, std::shared_ptr<const Collection> > collections;
               std::map<long, std::vector<std::shared_ptr<const Collection> > > migrated_collections;

               void read(
                   const long ownerrank,
                   const long senderrank,
                   bool is_forwarding, DataContainer &data,
                   InputStream &in
                   ) {

                   CHECK_STREAM_READ_BEGIN("serialize_deserialize", in);

                   std::shared_ptr<const Collection> coll = cm->build(in);

                   if (!is_forwarding) {
                       assert(!collections[ownerrank]);
                       collections[ownerrank] = coll;
                   } else {
                       migrated_collections[ownerrank].push_back(coll);
                   }

                   const Integer n_new_adapters = cm->n_elements(*coll);
                   data.reserve(data.size() + n_new_adapters);

                   auto e_begin = cm->elements_begin(*coll);
                   auto e_end   = cm->elements_end(*coll);

                   //!!! libmesh might create problems in this context
                   for (auto it = e_begin; it != e_end; ++it) {
                        auto tag = cm->tag(*coll, it);
                        
                        data.push_back(Adapter(&(*coll), cm->handle(*coll, it), tag, blow_up));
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
                       cm->serialize(*local_collection, begin, end, out);
                   } else {
                       auto it = collections.find(ownerrank);
                       assert(it != collections.end());
                       assert(std::distance(begin, end) > 0);
                       cm->serialize(*it->second, begin, end, out);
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
                      const Integer handle,
                      const Integer tag,
                      const double blow_up)
        {
            (*tree) += Adapter(collection, handle, tag, blow_up);
        }

        bool compute(const std::function<bool(const Adapter &, const Adapter &)> &f)
        {
            SerializerDeserializer serializer_deserializer(comm, cm, local_collection, blow_up);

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
            const Collection &collection,
            const std::vector<std::pair<int, int>> &master_slave_tags, 
            const double blow_up)
        {
            for(const auto &mst : master_slave_tags) {
                add_master_and_slave_pairing(mst.first, mst.second);
            }

            local_collection = make_ref(collection);

            auto collection_end   = cm->elements_end(collection);
            auto collection_begin = cm->elements_begin(collection);

            tree->reserve(cm->n_elements(collection));
            
            for(auto it = collection_begin; it != collection_end; ++it) {
                if(cm->skip(collection, it)) continue;
                
                const auto tag = cm->tag(collection, it);
                if(predicate->select(tag)) {
                    add_elem(&collection, cm->handle(collection, it), tag, blow_up);
                }
            }

            //////////////////////////////////////////////////////
            //////////////////////////////////////////////////////

            tree->root()->bound().static_bound().enlarge(1e-8);
            return tree->memory().n_data() > 0;
        }

        SingleCollectionOneMasterOneSlaveAlgorithm(
            Communicator &comm,
            const std::shared_ptr<CollectionManager<Collection>> &cm,
            const SearchSettings &settings = SearchSettings())
        : comm(comm), predicate(std::make_shared<moonolith::MasterAndSlave>()), cm(cm), settings(settings), blow_up(0.)
        {
            tree = SingleCollectionTree::New(predicate);
        }

    private:
        Communicator comm;
        std::shared_ptr<SingleCollectionTree> tree;
        std::shared_ptr<moonolith::MasterAndSlave> predicate;
        std::shared_ptr<const Collection> local_collection;
        std::shared_ptr<CollectionManager<Collection>> cm;
        SearchSettings settings;
        double blow_up;
    };
}

#endif //MOONOLITH_SINGLE_COLLECTION_ONE_MASTER_ONE_SLAVE_ALGORITHM_HPP
