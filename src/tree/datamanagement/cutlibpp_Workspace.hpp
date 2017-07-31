#ifndef CUTLIBPP_WORKSPACE_H
#define CUTLIBPP_WORKSPACE_H

#include "ParallelExpress.hpp"
#include "cutlibpp_Instance.hpp"

#include "cutlibpp_Describe.hpp"
#include "cutlibpp_LookUpTableBuilder.hpp"
#include "cutlibpp_AsynchLookUpTableBuilder.hpp"
#include "cutlibpp_SynchLookUpTableBuilder.hpp"
#include "cutlibpp_NTreeBoundSynchronize.hpp"
#include "cutlibpp_CheckCanRefine.hpp"
#include "cutlibpp_Exchange.hpp"
#include "cutlibpp_Collector.hpp"
#include "cutlibpp_Instance.hpp"
#include "cutlibpp_NodeAndProcCollector.hpp"
#include "cutlibpp_LoadBalancer.hpp"
#include "express_Profiler.hpp"

#include <sstream>
#include <cmath>
// #include <geom_GeomBase.hpp>

namespace cutlibpp {

//    class WorkStats {
//    public:
//        SizeType n_results;
//        SizeType n_false_candidates;
//    };

    template<class NTreeT>
    class Workspace : public cutk::VerboseObject {
    public:
        typedef typename NTreeT::Traits Traits;
        typedef typename Traits::Bound::StaticBound StaticBound;
        typedef typename Traits::DataType Adapter;

        typedef express::Array<cutk::shared_ptr<WorkBatch>, express::Resizable> BatchArrayT;
        typedef std::tuple<SizeType, SizeType, SizeType> Int3Tuple;
        typedef express::Array<Adapter, express::Resizable> DataContainer;
        typedef std::set<DataHandle>::const_iterator SelectionIter;

        /////////////////////////////////////////////////////////////////////////////////////////////////////////
        express::Array<BatchArrayT> batches;
        std::map<Int3Tuple, BatchArrayT> workspace;
        std::map<SizeType, cutk::shared_ptr<StaticBound> > bounds;
        std::map<SizeType, cutk::shared_ptr<DataContainer> > remoteData;

//        WorkStats stats;
        /////////////////////////////////////////////////////////////////////////////////////////////////////////

        void clear() {
            workspace.clear();
            batches.clear();
            remoteData.clear();
            bounds.clear();
        }

        template<class Map, class Key, class Value>
        static Value find_and_check(const Map &map, const Key &key, const Value &default_value) {
            auto it = map.find(key);
            assert(it != map.end());
            if (it == map.end()) return default_value;

            return it->second;
        }

        void initialize(express::Communicator &comm, const WorkTable &worktable) {
            const auto &work = worktable.work();
            clear();

            batches.resize(comm.size());

            //reorganize work batches
            for (auto w : work) {
                if (w->getWorker() == comm.rank()) {
                    //Add to local workspace
                    const SizeType gId = w->getGlobalHandle();
                    const SizeType rank1 = w->getRank() < comm.rank() ? w->getRank() : comm.rank();
                    const SizeType rank2 = w->getRank() > comm.rank() ? w->getRank() : comm.rank();

                    workspace[std::make_tuple(gId, rank1, rank2)].push_back(w);

                    CUTK_ASSERT(workspace[std::make_tuple(gId, rank1, rank2)].size() <= 2);

                } else {
                    assert(w->getWorker() < comm.size());
                    assert(w->getWorker() >= 0);
                    batches[w->getWorker()].push_back(w);
                }
            }


            if(this->verbose()) {
                express::RootDescribe("Workspace: initialization complete", comm, std::cout);
            }
        }

        template<class Read, class Write>
        void exchange(express::Communicator &comm, const NTreeT &tree, Read read, Write write) {
            using namespace cutk;
            using namespace express;
            // using namespace geom;

            assert(!comm.hasPendingRequests());

            Array<OutputBuffer> os(comm.size());
            Array<SizeType> mapping(tree.memory().nData());

            if(this->verbose()) {
                RootDescribe("Workspace: exchange begin", comm, std::cout);
            }

            for (SizeType r = 0; r < comm.size(); ++r) {
                if (batches[r].empty()) continue;

                std::set<DataHandle> selection;

                SizeType nIndices = 0;
                for (auto w : batches[r]) {
                    nIndices += w->nElements();
                    for (auto it = w->begin(); it != w->end(); ++it) {
                        selection.insert(*it);
                    }
                }

                SizeType index = 0;
                for (auto k : selection) {
                    mapping[k] = index++;
                }

                OutputBuffer &out = os[r];
                out.requestSpace(3 * sizeof(SizeType) + nIndices * sizeof(SizeType) + batches[r].size() *
                                                                                      (sizeof(SizeType) +
                                                                                       NTreeT::Traits::Dimension * 2 *
                                                                                       sizeof(double)));


                ///////////////////////////////////////////////////////////////////////
                const SizeType nBatches = batches[r].size();
                out << nBatches;
                for (auto w : batches[r]) {
                    out << w->getRank();
                    out << w->getGlobalHandle();
                    out << tree.getNode(w->getNode())->getBound().staticBound();

                    out << SizeType(w->nElements());
                    for (auto it = w->begin(); it != w->end(); ++it) {
                        out << mapping[*it];
                    }
                }


                std::vector<SizeType> handles;
                handles.reserve(selection.size());

                for (auto it = selection.begin(); it != selection.end(); ++it) {
                    handles.push_back(tree.getData(*it).handle());
                }

                write(comm.rank(), r, handles.begin(), handles.end(), tree.memory().data(), out);
                ///////////////////////////////////////////////////////////////////////
            }

            Array<InputBuffer> is(comm.size());
            const SizeType nIncoming = comm.iSendRecvAll(os, is);

            for (SizeType k = 0; k < nIncoming; ++k) {
                SizeType rank, index;
                while (!comm.testRecvAny(&rank, &index)) { }

                InputBuffer &in = is[rank];

                ///////////////////////////////////////////////////////////////////////
                SizeType nBatches;
                in >> nBatches;

                for (SizeType b = 0; b < nBatches; ++b) {
                    StaticBound bound;
                    cutk::shared_ptr<WorkBatch> w = cutk::make_shared<WorkBatch>();

                    SizeType relatedRank;
                    NodeHandle gId;

                    in >> relatedRank;
                    in >> gId;
                    in >> bound;

                    auto &boundptr = bounds[gId];
                    if (!boundptr) {
                        boundptr = cutk::make_shared<StaticBound>(std::move(bound));
                    }

                    w->setRank(relatedRank);
                    w->setOwnerRank(rank);

                    SizeType nElements;
                    Array<SizeType> elements;
                    in >> nElements;
                    for (SizeType e = 0; e < nElements; ++e) {
                        SizeType eId;
                        in >> eId;
                        w->insert(eId);
                    }

                    const SizeType rank1 = w->getRank() < rank ? w->getRank() : rank;
                    const SizeType rank2 = w->getRank() > rank ? w->getRank() : rank;

                    workspace[std::make_tuple(gId, rank1, rank2)].push_back(w);
                    CUTK_ASSERT(workspace[std::make_tuple(gId, rank1, rank2)].size() <= 2);
                }

                cutk::shared_ptr<DataContainer> remoteDataForRank = cutk::make_shared<DataContainer>();
                read(rank, rank, false, *remoteDataForRank, in);
                ///////////////////////////////////////////////////////////////////////

                remoteData[rank] = remoteDataForRank;
                in.clear();
            }

            comm.waitAll();
            is.clear();
            os.clear();


            if(this->verbose()) {
                RootDescribe("Workspace: exchange end", comm, std::cout);
            }
        }

        template<class Function>
        SizeType apply(express::Communicator &comm, NTreeT &tree, const cutk::shared_ptr<Predicate> &predicate,
                   Function fun) {

            SizeType  n_success = 0;
            exec(comm, tree, [predicate, &fun, &n_success](const SizeType rank1, DataContainer &data1,
                                               const SelectionIter &begin1, const SelectionIter &end1,
                                               const SizeType rank2, DataContainer &data2,
                                               const SelectionIter &begin2, const SelectionIter &end2,
                                               const StaticBound &bound, const bool is_self_intersection
            ) {
                n_success += DetermineAndApplyAux(data1, begin1, end1, data2, begin2, end2, predicate, bound, fun,
                                     is_self_intersection);
            }
            );

            return n_success;
        }

        class ProcPairCandidates : public cutk::Describable {
        public:
            typedef std::vector<std::pair<SizeType, SizeType> > CandidateVector;

            ProcPairCandidates(const SizeType rank1, const SizeType rank2, const bool isOriginatedLocally = true)
                    : _rank1(rank1), _rank2(rank2), _isOriginatedLocally(isOriginatedLocally) { }

            inline SizeType getRank1() const {
                return _rank1;
            }

            inline SizeType getRank2() const {
                return _rank2;
            }

            CandidateVector &candidates() {
                return _candidates;
            }

            void describe(std::ostream &os) const {
                os << "ranks: {" << getRank1() << ", " << getRank2() << "}\n";
                os << "npairs: " << _candidates.size() << "\n";
            }

            inline bool isOriginatedLocally() const { return _isOriginatedLocally; }


        private:
            SizeType _rank1, _rank2;
            CandidateVector _candidates;
            bool _isOriginatedLocally;
        };

        class Candidates {
        public:
            std::map<std::pair<SizeType, SizeType>, std::shared_ptr<ProcPairCandidates> > rank2Candidates;
            express::Array<std::vector<cutk::shared_ptr<ProcPairCandidates> > > assignedCands;

            void finalizeOn(express::Communicator &comm) {

                using namespace express;
                using namespace cutk;

                SizeType localCandidates = 0;
                for (auto r2c : rank2Candidates) {
                    localCandidates += r2c.second->candidates().size();
                }

                SizeType cumSum = 0;
                comm.exscan(&localCandidates, &cumSum, 1, express::MPISum());
                SizeType total = cumSum + localCandidates;
                SizeType realTotal = localCandidates;
                comm.allReduce(&realTotal, 1, express::MPISum());
                comm.broadcast(&total, 1, comm.size() - 1);
                const SizeType avg = total / comm.size();
                const SizeType remainder = total % comm.size();

                const SizeType r = comm.rank();
                const SizeType begin = avg * r + Math<SizeType>::Min(r, remainder);
                const SizeType end = avg * (r + 1) + Math<SizeType>::Min(r + 1, remainder);

                SizeType current = cumSum;
//                SynchDescribe("load: "  + ToString(end-begin) + " current: " + ToString(localCandidates) +
//                                      "\nnow  [" + ToString(current) + "-" + ToString(current + localCandidates) +  "]" +
//                                      "\nafter[" + ToString(begin) + "-" + ToString(end) +  "]"
//                        , comm, std::cout);


                auto r2cIter = rank2Candidates.begin();
                SizeType offset = 0;

                assignedCands.clear();
                assignedCands.resize(comm.size());


//                std::stringstream ss;
//                if(comm.isRoot()) ss << "------------------------------ PLANNING ---------------------------------\n";

                for (SizeType rr = 0; rr < comm.size() && r2cIter != rank2Candidates.end(); ++rr) {
                    const SizeType remoteBegin = avg * rr + Math<SizeType>::Min(rr, remainder);
                    const SizeType remoteEnd = avg * (rr + 1) + Math<SizeType>::Min(rr + 1, remainder);
                    const SizeType rangeSize = remoteEnd - remoteBegin;

                    const SizeType rank1 = r2cIter->first.first;
                    const SizeType rank2 = r2cIter->first.second;

                    auto candptr = make_shared<ProcPairCandidates>(rank1, rank2);

                    for (; r2cIter != rank2Candidates.end();) {

//                        if(comm.isRoot()) {
//                            std::cout << rr << ": [" << remoteBegin << "-" << remoteEnd << "] current " << current << std::endl;
//                        }

                        if (current >= remoteBegin && current < remoteEnd) {
                            auto &candtomove = r2cIter->second->candidates();
                            auto &candidates = candptr->candidates();

                            const SizeType nmax = candtomove.size();
                            const SizeType n = Math<SizeType>::Min(remoteEnd - current, nmax - offset);
                            //Move to other proc
                            candidates.insert(candidates.end(),
                                              candtomove.begin() + offset,
                                              candtomove.begin() + offset + n);

                            current += n;
                            offset += n;

                            if (offset == nmax) {
                                ++r2cIter;
                                offset = 0;

                                assignedCands[rr].push_back(candptr);

                                if(r2cIter != rank2Candidates.end()) {
                                    candptr = make_shared<ProcPairCandidates>(r2cIter->first.first, r2cIter->first.second);
                                }
                            }
                        } else {
                            //nothing to do here
                            break;
                        }
                    }

                    if (!candptr->candidates().empty()) {
                        assignedCands[rr].push_back(candptr);
                    }

//                    SizeType ntomove = 0;
//                    for(auto candptr : assignedCands[rr]) {
//                        ntomove += candptr->candidates().size();
//                    }
//
//                    if(ntomove>0) ss << comm.rank() << " - > " << rr << " " << ntomove << "\n";
                }


                rank2Candidates.clear();

//                express::SynchDescribe(ss.str(), comm, std::cout);
            }


        };

        template<class PairsIter>
        static void create_separate_index(const PairsIter &begin, const PairsIter &end,
                                          std::set<SizeType> &firsts,
                                          std::set<SizeType> &seconds
        ) {
            for (PairsIter it = begin; it != end; ++it) {
                firsts.insert(it->first);
                seconds.insert(it->second);
            }
        }

        static void create_mapping(const std::set<SizeType> &set, std::vector<SizeType> &mapping) {
            if (set.empty()) return;
            mapping.resize(*set.rbegin() + 1, -1);

            SizeType index = 0;
            for (auto i : set) {
                assert(i < mapping.size());
                assert(i >= 0);

                mapping[i] = index++;
            }
        }

        template<class CandidateVector, class Data1, class Data2, class Function>
        SizeType compute_for_candidates(CandidateVector &candidates, Data1 &data1, Data2 &data2,
                                    const cutk::shared_ptr<Predicate> &predicate, Function fun) {
            SizeType n_success = 0;
            for (auto pair : candidates) {
                auto &a1 = data1.at(pair.first);
                auto &a2 = data2.at(pair.second);

                CUTK_ASSERT(predicate);

                if (predicate && !predicate->areMasterAndSlave(a1.tag(), a2.tag())) {
                    n_success += fun(a2, a1);
                } else {
                    n_success += fun(a1, a2);

                }
            }

            return n_success;
        }

        template<class Function>
        SizeType compute(express::Communicator &comm, NTreeT &tree, Candidates &candidates,
                     const cutk::shared_ptr<Predicate> &predicate,
                     Function fun) {
            using namespace express;

            SizeType total = 0;
            SizeType n_success = 0;
            for (auto candptr : candidates.assignedCands[comm.rank()]) {
                if (!candptr) {
                    std::cerr << "Workspace::compute(...) should never happen" << std::endl;
                    continue;
                }

                const SizeType rank1 = candptr->getRank1();
                const SizeType rank2 = candptr->getRank2();

                if (candptr->isOriginatedLocally()) {
                    if (rank1 == comm.rank()) {
                        if (rank2 == comm.rank()) {
                            n_success += compute_for_candidates(candptr->candidates(), tree.memory().data(), tree.memory().data(),
                                                   predicate,
                                                    fun);
                        } else {
                            auto data2ptr = remoteData[rank2];
                            n_success +=  compute_for_candidates(candptr->candidates(), tree.memory().data(), *data2ptr, predicate,
                                                   fun);
                        }
                    } else if (rank2 == comm.rank()) {
                        auto data1ptr = remoteData[rank1];
                        n_success += compute_for_candidates(candptr->candidates(), *data1ptr, tree.memory().data(), predicate,
                                               fun);

                    } else {
                        auto data1ptr = remoteData[rank1];
                        auto data2ptr = remoteData[rank2];

                        assert(bool(data1ptr));
                        assert(bool(data2ptr));

                        n_success += compute_for_candidates(candptr->candidates(), *data1ptr, *data2ptr, predicate, fun);
                    }
                } else {
                    auto data1ptr = remoteData[rank1];
                    auto data2ptr = remoteData[rank2];

                    assert(bool(data1ptr));
                    assert(bool(data2ptr));

                    n_success += compute_for_candidates(candptr->candidates(), *data1ptr, *data2ptr, predicate, fun);
                }

                total += candptr->candidates().size();
            }

//            SynchDescribe("pairs: " + cutk::ToString(total), comm, std::cout);
            return n_success;
        }

        template<class MigrateRead, class MigrateWrite>
        void migrate(express::Communicator &comm, const NTreeT &tree, Candidates &candidates,
                     MigrateRead migrate_read,
                     MigrateWrite migrate_write) {

            using namespace express;
            using namespace cutk;

            Array<OutputBuffer> outputs(comm.size());


            Array<std::set<SizeType> > buffer(comm.size());
            Array<std::vector<SizeType> > mappings(comm.size());

//            std::stringstream ss;

            for (SizeType r = 0; r < comm.size(); ++r) {
                if (r == comm.rank()) continue;

                auto candvector = candidates.assignedCands[r];

                if (candvector.empty()) continue;

                std::set<SizeType> touched;
                SizeType nBatches = 0;
                for (auto candptr : candvector) {
                    if (candptr->candidates().empty()) continue;

                    create_separate_index(candptr->candidates().begin(),
                                          candptr->candidates().end(),
                                          buffer[candptr->getRank1()],
                                          buffer[candptr->getRank2()]);

                    touched.insert(candptr->getRank1());
                    touched.insert(candptr->getRank2());
                    ++nBatches;
                }

                if (touched.empty()) continue;

                for (auto t: touched) {
                    create_mapping(buffer[t], mappings[t]);
                }

                //Start writing
                auto &os = outputs[r];


                const SizeType nMeshes = touched.size();
                os << nMeshes; //WRITE 1

//                assert(nMeshes >= 2);

                for (auto t : touched) {
                    os << t; //WRITE 2

                    if (t == comm.rank()) {
                        assert(!buffer[t].empty());

                        std::vector<SizeType> handles;
                        handles.reserve(buffer[t].size());

                        for (auto it = buffer[t].begin(); it != buffer[t].end(); ++it) {
                            handles.push_back(tree.getData(*it).handle());
                            assert(handles.back() >= 0);
                        }
                        migrate_write(t, r, handles.begin(), handles.end(), tree.memory().data(), os); //WRITE 3
                    } else {
                        assert(remoteData[t]);
                        assert(!buffer[t].empty());

                        std::vector<SizeType> handles(buffer[t].begin(), buffer[t].end());
                        migrate_write(t, r, handles.begin(), handles.end(), *remoteData[t], os); //WRITE 3
                    }
                }

                SizeType count = 0;


                os << nBatches; //WRITE 4
                for (auto candptr : candvector) {
                    if (candptr->candidates().empty()) continue;

                    const auto rank1 = candptr->getRank1();
                    const auto rank2 = candptr->getRank2();

                    auto &map_first = mappings[rank1];
                    auto &map_second = mappings[rank2];

                    const SizeType nCandidates = candptr->candidates().size();
                    count += nCandidates;

                    assert(nCandidates > 0);

                    os << rank1 << rank2 << nCandidates; //WRITE 5 6 7
                    for (auto canditer : candptr->candidates()) {
                        assert(canditer.first >= 0);
                        assert(canditer.first < map_first.size());

                        assert(canditer.second >= 0);
                        assert(canditer.second < map_second.size());

                        const SizeType first = map_first[canditer.first];
                        const SizeType second = map_second[canditer.second];
                        os << first; //WRITE 8
                        os << second; //WRITE 9
                    }
                }

//                ss << comm.rank() << " -> " << r << " " << count << "\n";

                //clean after ourselves
                for (auto t: touched) {
                    buffer[t].clear();
                    mappings[t].clear();
                }
            }


            Array<InputBuffer> inputs(comm.size());
            const SizeType nIncoming = comm.iSendRecvAll(outputs, inputs);

            Array<SizeType> offsets(comm.size());
            offsets.allSet(0);

            for (SizeType k = 0; k < nIncoming; ++k) {
                SizeType rank, index;
                while (!comm.testRecvAny(&rank, &index)) { }
                auto &is = inputs[rank];

                assert(rank != comm.rank());

                SizeType nMeshes;

                is >> nMeshes; //READ 1


                for (SizeType i = 0; i < nMeshes; ++i) {
                    SizeType r;
                    is >> r; //READ 2

                    auto &data = remoteData[r];
                    if (!data) {
                        data = make_shared<DataContainer>();
                    }

                    const SizeType offset = data->size();

                    assert(is.good());

//                    std::cout << comm << "n_bytes to read " << is.size() << " from " << r << " sent by " << rank << std::endl;


                    migrate_read(r, rank, true, *data, is); //READ 3

//                    std::cout << comm << " done " << std::endl;
                    offsets[r] = offset;
                }

                SizeType nBatches;
                is >> nBatches; //READ 4

                for (SizeType i = 0; i < nBatches; ++i) {
                    SizeType rank1, rank2, nCandidates;
                    is >> rank1; //READ 5
                    is >> rank2; //READ 6
                    is >> nCandidates; //READ 7
                    const SizeType offset1 = offsets[rank1];
                    const SizeType offset2 = offsets[rank2];

                    auto candptr = std::make_shared<ProcPairCandidates>(rank1, rank2, false);
                    candptr->candidates().reserve(nCandidates);

                    for (SizeType j = 0; j < nCandidates; ++j) {
                        SizeType index1, index2;
                        is >> index1; //READ 8
                        is >> index2; //READ 9
                        candptr->candidates().push_back(std::make_pair(index1 + offset1, index2 + offset2));
                    }

                    candidates.assignedCands[comm.rank()].push_back(candptr);
                }
            }

            comm.waitAll();
            comm.clear();

//            SynchDescribe(ss.str(), comm, std::cout);
        }

        void determine_and_collect(express::Communicator &comm, NTreeT &tree,
                                   const cutk::shared_ptr<Predicate> &predicate,
                                   Candidates &candidates) {


            exec(comm, tree, [predicate, &candidates](const SizeType rank1, DataContainer &data1,
                                                      const SelectionIter &begin1, const SelectionIter &end1,
                                                      const SizeType rank2, DataContainer &data2,
                                                      const SelectionIter &begin2, const SelectionIter &end2,
                                                      const StaticBound &bound, const bool is_self_intersection
            ) {
                using std::make_pair;
                using std::make_shared;

                auto ret = candidates.rank2Candidates.insert(
                        make_pair(
                                make_pair(rank1, rank2),
                                make_shared<ProcPairCandidates>(rank1, rank2)
                        ));

                auto it = ret.first;
                DetermineAndCollectAux(data1, begin1, end1, data2, begin2, end2, predicate, bound,
                                       it->second->candidates(), is_self_intersection);
            }
            );

            candidates.finalizeOn(comm);
        }

        template<class DataT>
        static bool MustDiscardPair(DataT &a1, DataT &a2, const cutk::shared_ptr<Predicate> &predicate,
                                    const StaticBound &bound) {
            using namespace express;

            const auto &bound1 = a1.getBound().staticBound();
            const auto &bound2 = a2.getBound().staticBound();

//            const auto &min1 = a1.getBound().staticBound().min();
//            const auto &min2 = a2.getBound().staticBound().min();

            //skip duplicate intersections (pair will be computed in adjacent node)
            for (SizeType d = 0; d < bound1.nDims(); ++d) {
//                const auto m1 = min1[d];
//                const auto m2 = min2[d];

                const auto m1 = bound1.getMinAt(d);
                const auto m2 = bound2.getMinAt(d);
                CUTK_ASSERT(Numerics<double>::Eps() > 0);

                if (m1 <= bound.getMinAt(d) && m2 <= bound.getMinAt(d)) {
                    return true;
                }
            }

            if (!a1.getBound().intersects(a2.getBound())) {
                return true;
            }

            if (predicate && !predicate->tagsAreRelated(a1.tag(), a2.tag())) {
                return true;
            }

            return false;
        }

        static void DetermineAndCollectAux(DataContainer &data1, const SelectionIter &begin1, const SelectionIter &end1,
                                           DataContainer &data2, const SelectionIter &begin2, const SelectionIter &end2,
                                           const cutk::shared_ptr<Predicate> &predicate,
                                           const StaticBound &bound,
                                           std::vector<std::pair<SizeType, SizeType> > &candidates,
                                           const bool is_self_intersection) {
            using namespace express;

            if (is_self_intersection) {
                assert(begin1 == begin2);
                assert(end1 == end2);

                for (SelectionIter it1 = begin1; it1 != end1; ++it1) {
                    auto &a1 = data1[*it1];

                    SelectionIter it2 = it1;
                    for (++it2; it2 != end2; ++it2) {
                        auto &a2 = data2[*it2];

                        if (MustDiscardPair(a1, a2, predicate, bound)) {
                            continue;
                        }

                        candidates.push_back(std::pair<SizeType, SizeType>(*it1, *it2));
                    }
                }

            } else {
                for (SelectionIter it1 = begin1; it1 != end1; ++it1) {
                    auto &a1 = data1[*it1];

                    for (SelectionIter it2 = begin2; it2 != end2; ++it2) {
                        auto &a2 = data2[*it2];

                        if (MustDiscardPair(a1, a2, predicate, bound)) {
                            continue;
                        }

                        candidates.push_back(std::pair<SizeType, SizeType>(*it1, *it2));
                    }
                }
            }
        }

        template<class Function>
        static SizeType DetermineAndApplyAux(DataContainer &data1, const SelectionIter &begin1, const SelectionIter &end1,
                                         DataContainer &data2, const SelectionIter &begin2, const SelectionIter &end2,
                                         const cutk::shared_ptr<Predicate> &predicate,
                                         const StaticBound &bound,
                                         Function fun, const bool is_self_intersection) {
            using namespace express;

            SizeType n_success = 0;
            if (is_self_intersection) {
                assert(begin1 == begin2);
                assert(end1 == end2);

                for (SelectionIter it1 = begin1; it1 != end1; ++it1) {
                    auto &a1 = data1[*it1];

                    SelectionIter it2 = it1;
                    for (++it2; it2 != end2; ++it2) {
                        auto &a2 = data2[*it2];

                        if (MustDiscardPair(a1, a2, predicate, bound)) {
                            continue;
                        }


                        CUTK_ASSERT(predicate);

                        if (predicate && !predicate->areMasterAndSlave(a1.tag(), a2.tag())) {
                            n_success += fun(a2, a1);
                        } else {
                            n_success += fun(a1, a2);
                        }
                    }
                }

            } else {
                for (SelectionIter it1 = begin1; it1 != end1; ++it1) {
                    auto &a1 = data1[*it1];

                    for (SelectionIter it2 = begin2; it2 != end2; ++it2) {
                        auto &a2 = data2[*it2];

                        if (MustDiscardPair(a1, a2, predicate, bound)) {
                            continue;
                        }

                        CUTK_ASSERT(predicate);

                        if (predicate && !predicate->areMasterAndSlave(a1.tag(), a2.tag())) {
                            n_success += fun(a2, a1);

                        } else {
                            n_success += fun(a1, a2);
                        }
                    }
                }
            }

            return n_success;
        }

        template<typename Function>
        void exec(express::Communicator &comm, NTreeT &tree, Function fun) {
            for (auto &worktuple : workspace) {
                cutk::shared_ptr<WorkBatch> w1;
                cutk::shared_ptr<WorkBatch> w2;
                bool is_self_intersection = false;

                CUTK_ASSERT(worktuple.second.size() == 2 || worktuple.second.size() == 1);
                if (worktuple.second.size() == 2) {
                    w1 = worktuple.second[0];
                    w2 = worktuple.second[1];
                } else if (worktuple.second.size() == 1) {
                    w1 = worktuple.second[0];
                    w2 = worktuple.second[0];
                    is_self_intersection = true;
                } else {
                    std::cerr << comm << "[Error] Workspace<Tree>, Wrong number of batches: " <<
                    worktuple.second.size() << std::endl;
                    CUTK_ASSERT(false);
                    return;
                }

                const SizeType nodeId = std::get<0>(worktuple.first);
                const SizeType rank1 = w1->getOwnerRank();
                const SizeType rank2 = w2->getOwnerRank();

                auto bIt = bounds.find(nodeId);
                CUTK_ASSERT(bIt != bounds.end() || (rank1 == comm.rank() && rank2 == comm.rank()));

                const bool isLocal = bIt == bounds.end();

                const StaticBound &bound = isLocal ? tree.getNode(w1->getNode())->getBound().staticBound()
                                                   : (*(bIt->second));

                DataContainer *data1 = NULL;
                DataContainer *data2 = NULL;

                if (rank1 == comm.rank()) {
                    data1 = &tree.memory().data();
                } else {
                    CUTK_ASSERT(remoteData[rank1]);
                    data1 = &(*remoteData[rank1]);
                }

                if (rank2 == comm.rank()) {
                    data2 = &tree.memory().data();
                } else {
                    CUTK_ASSERT(remoteData[rank2]);
                    data2 = &(*remoteData[rank2]);
                }

                fun(rank1, *data1, w1->begin(), w1->end(),
                    rank2, *data2, w2->begin(), w2->end(),
                    bound, is_self_intersection);
            }
        }
    };
}

#endif //CUTLIBPP_WORKSPACE_H

