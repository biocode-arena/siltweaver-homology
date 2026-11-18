#include "stream.hpp"
#include "forward.hpp"
#include "groups.hpp"

static bool small_search(const char *query,const char *database,const char *output,int threads) {
    omp_set_dynamic(0); omp_set_num_threads(threads);
    std::vector<Protein> nodes;
    std::unordered_map<std::string,int> known;
    std::vector<std::vector<std::string>> targets;
    std::vector<std::pair<std::string,int>> queries;
    uint64_t residues=0;
    auto add=[&](Protein &p) {
        std::string key(p.seq.begin(),p.seq.end());
        auto [it,fresh]=known.emplace(std::move(key),nodes.size());
        if(fresh) {nodes.push_back(p);targets.emplace_back();}
        return it->second;
    };
    FastaReader df(database), qf(query); Protein p;
    while(df.next(p)) {
        int id=add(p);targets[id].push_back(p.id);residues+=p.seq.size();
        if(nodes.size()>26000 || residues>10000000) return false;
    }
    if(nodes.empty()) throw std::runtime_error("Empty database FASTA");
    while(qf.next(p)) {
        queries.emplace_back(p.id,add(p));
        if(nodes.size()>26000) return false;
    }
    if(queries.empty()) throw std::runtime_error("Empty query FASTA");
    known.clear();
    Network graph(nodes);
    double tic=omp_get_wtime();
    graph.direct_search();
    std::fprintf(stderr,"Direct graph %.2fs\n",omp_get_wtime()-tic);
    tic=omp_get_wtime();
    LocalContexts contexts(nodes,graph.raw);
    std::vector<Columns> columns;
    std::vector<Beliefs> next_beliefs;
    Graph second;
    {
        std::vector<Beliefs> beliefs;
        graph.make_profiles(graph.raw,36,&columns,false,nullptr,&beliefs);
        std::fprintf(stderr,"Contexts and initial profiles %.2fs\n",omp_get_wtime()-tic);
        tic=omp_get_wtime();
        ColumnSpace first_space(columns,nodes,&contexts);
        Graph first_net=graph.profile_graph(first_space);
        Graph neighbors=profile_neighbors(first_net,34.5f);
        first_net.clear();
        graph.make_profiles(neighbors,34.5f,&columns,false,&first_space,&next_beliefs,&beliefs);
    }
    {
        ColumnSpace final_space(columns,nodes,&contexts);
        second=graph.profile_graph(final_space);
        Graph expanded=profile_neighbors(second,35.5f);
        graph.make_profiles(expanded,35.5f,&columns,false,&final_space,nullptr,&next_beliefs);
    }
    next_beliefs.clear();
    ColumnSpace deep_space(columns,nodes,&contexts);
    columns.clear();contexts.position.clear();
    Graph refined=graph.profile_graph(deep_space);
    graph.raw.clear();
    std::fprintf(stderr,"Profile comparisons %.2fs\n",omp_get_wtime()-tic);
    MultipleWalks neighborhoods(refined);Neighborhoods prior(second);
    std::array<GroupEvidence,3> groups{
        GroupEvidence(refined,second,45),GroupEvidence(refined,second,60),GroupEvidence(refined,second,78)};
    PathSum summed(deep_space.book);
    float floor=std::clamp(float(std::log2(190.*std::max<uint64_t>(1,residues))-5.6),19.f,27.f);
    std::vector<std::vector<NamedHit>> results(nodes.size());
    std::vector<int> active;
    std::vector<bool> requested(nodes.size(),false);
    for(auto &[name,q]:queries) if(!requested[q]) {active.push_back(q);requested[q]=true;}
    struct Candidate {
        int target;
        float base,group,extra;
        bool compare;
    };
    std::vector<std::vector<Candidate>> pending(nodes.size());
    #pragma omp parallel for schedule(dynamic,2)
    for(int a=0;a<(int)active.size();++a) {
        int q=active[a];
        auto scores=neighborhoods.rank(q);
        auto previous=prior.rank(second,q);
        std::vector<float> replicated(nodes.size()),direct(nodes.size());
        for(auto &partition:groups) partition.accumulate(q,replicated);
        for(auto e:refined[q]) direct[e.id]=e.score;
        for(int t=0;t<(int)scores.size();++t) {
            if(targets[t].empty() || t==q) continue;
            float old=previous[t],b=scores[t];
            b=std::max(old-.5f,b-.9f*std::max(0.f,b-std::max(35.f,old+1.f)));
            if(b+2.5f>=floor || (replicated[t]>=floor && b+6.5f>=floor))
                pending[q].push_back({t,b,replicated[t],2.5f,direct[t]<65});
        }
    }
    // The partition sum is symmetric under swapping the two sequences,
    // and under reversing both. Reciprocal queries share both evaluations.
    #pragma omp parallel for schedule(dynamic,2)
    for(int a=0;a<(int)active.size();++a) {
        int q=active[a];
        for(auto &hit:pending[q]) {
            if(!hit.compare) continue;
            int t=hit.target;
            Candidate *reciprocal=nullptr;
            if(requested[t]) {
                auto &row=pending[t];
                auto it=std::lower_bound(row.begin(),row.end(),q,[](const Candidate &h,int id){return h.target<id;});
                if(it!=row.end() && it->target==q && it->compare) {
                    if(t<q) continue;
                    reciprocal=&*it;
                }
            }
            float len=graph.composition[q].length_term+graph.composition[t].length_term;
            float forward=.375f*summed.score(deep_space.states[q],deep_space.states[t])+4.61f-len;
            float reverse=.375f*summed.score(deep_space.states[q],deep_space.reversed[t])+4.61f-len;
            float evidence=forward-.65f*std::max(0.f,reverse-19.f);
            hit.extra=std::clamp(.24f*(evidence-22.f),-1.4f,2.5f);
            if(reciprocal) reciprocal->extra=hit.extra;
        }
    }
    #pragma omp parallel for schedule(dynamic,8)
    for(int a=0;a<(int)active.size();++a) {
        int q=active[a];
        for(auto hit:pending[q]) {
            float b=hit.base+hit.extra;
            float group_score=hit.group-3.f+.22f*std::clamp(b-27.f,-20.f,12.f);
            b=std::max(b,std::min({40.f,b+4.f,group_score}));
            if(b>=floor) for(const auto &id:targets[hit.target]) results[q].push_back({b,id});
        }
        if(!targets[q].empty()) {
            float self=adjusted_bits(smith_waterman(Profile(nodes[q].seq),nodes[q].seq),graph.raw_cal[q],graph.composition[q],graph.composition[q]);
            for(const auto &id:targets[q]) results[q].push_back({self,id});
        }
        trim(results[q]);
    }
    if(std::all_of(results.begin(),results.end(),[](auto &v){return v.empty();}) && !targets[0].empty()) {
        int q=queries[0].second;
        float b=adjusted_bits(smith_waterman(Profile(nodes[q].seq),nodes[0].seq),graph.raw_cal[q],graph.composition[q],graph.composition[0]);
        results[q].push_back({b,targets[0][0]});
    }
    write_hits(output,queries,nodes,results,residues);
    return true;
}
static void search(const char *q,const char *d,const char *o,int n) {
#ifndef SILT_FORCE_STREAM
    if(std::filesystem::file_size(d)<=18000000 && std::filesystem::file_size(q)<=18000000 && small_search(q,d,o,n)) return;
#endif
    stream_search(q,d,o,n);
}
int main(int argc,char **argv) {
    if(argc!=5) {std::fprintf(stderr,"Usage: %s queries.faa db.faa out.tsv threads\n",argv[0]);return 2;}
    omp_set_max_active_levels(1);
    try { search(argv[1],argv[2],argv[3],std::max(1,std::stoi(argv[4]))); }
    catch(const std::exception &ex) {std::fprintf(stderr,"%s\n",ex.what());return 1;}
    return 0;
}
