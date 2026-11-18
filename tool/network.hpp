#pragma once
#include "index.hpp"
#include "columns.hpp"
#include <queue>
#include <unordered_map>

using Graph = std::vector<std::vector<Edge>>;

static void symmetrize(Graph &g) {
    // The caller supplies upper-triangular rows. Visit in reverse order
    // so newly appended reverse edges are never copied again.
    for(int q=int(g.size())-1;q>=0;--q) {
        for(Edge e:g[q]) g[e.id].push_back({q,e.score});
    }
    #pragma omp parallel for schedule(dynamic,32)
    for(int q=0;q<(int)g.size();++q) std::sort(g[q].begin(),g[q].end(),edge_better);
}
struct Network {
    const std::vector<Protein> &nodes;
    std::vector<Composition> composition;
    std::vector<Calibration> raw_cal;
    Graph raw;
    std::vector<Profile> profiles;
    explicit Network(const std::vector<Protein>& data):nodes(data),raw(data.size()) {
        for(auto &p:nodes) {
            composition.emplace_back(p.seq); raw_cal.emplace_back(composition.back());
        }
    }
    void direct_search() {
        #pragma omp parallel for schedule(dynamic,1)
        for(int q=0;q<(int)nodes.size();++q) {
            Profile profile(nodes[q].seq);
            auto screen=gapless_kernel(profile.byte_stride);
            for(int t=q+1;t<(int)nodes.size();++t) {
                float len=composition[q].length_term+composition[t].length_term;
                if(screen(profile,nodes[t].seq)<33+2.4f*len) continue;
                int s=smith_waterman(profile,nodes[t].seq);
                float bits=adjusted_bits(s,raw_cal[q],composition[q],composition[t]);
                if(bits>=21) raw[q].push_back({t,bits});
            }
        }
        symmetrize(raw);
    }
    void make_profiles(const Graph &edges,float threshold,std::vector<Columns> *columns,bool keep,const ColumnSpace *space=nullptr,
                       std::vector<Beliefs> *belief=nullptr,const std::vector<Beliefs> *prior=nullptr) {
        if(belief) belief->resize(nodes.size());
        if(keep) profiles.resize(nodes.size());
        if(columns) columns->resize(nodes.size());
        #pragma omp parallel for schedule(dynamic,4)
        for(int q=0;q<(int)nodes.size();++q) {
            Profile p(nodes[q].seq);
            std::vector<Member> members;
            for(Edge e:edges[q]) {
                if(e.score<threshold) break;
                members.push_back({&nodes[e.id].seq,e.score,e.id});
            }
            if(members.empty()) {
                if(columns) (*columns)[q]=single_columns(nodes[q].seq);
                if(belief) (*belief)[q]=single_beliefs(nodes[q].seq);
            } else if(space) {
                auto align=[&](const Member &h) {
                    auto &a=space->states[q], &b=space->states[h.index];
                    return trace_symbols(nodes[q].seq,*h.seq,[&](int i,int j){
                        return space->book.scores[a[i]][b[j]];
                    },ColumnBook::gap_open,ColumnBook::gap_extend);
                };
                p=fit_profile(nodes[q].seq,align,members,threshold,columns ? &(*columns)[q] : nullptr,belief ? &(*belief)[q] : nullptr,prior);
            } else {
                p=build_profile(nodes[q].seq,p,members,threshold,columns ? &(*columns)[q] : nullptr,belief ? &(*belief)[q] : nullptr,prior);
            }
            if(keep) profiles[q]=std::move(p);
        }
    }

    Graph profile_graph(const ColumnSpace &space) const {
        auto &book=space.book;
        auto &states=space.states,&reversed=space.reversed;
        constexpr float to_bits=.375f/ColumnBook::precision;
        constexpr int op=ColumnBook::gap_open,ex=ColumnBook::gap_extend;
        std::vector<float> median(nodes.size()),spread(nodes.size());
        #pragma omp parallel for schedule(dynamic,4)
        for(int q=0;q<(int)nodes.size();++q) {
            Profile p=book.pack(states[q]);
            std::array<float,96> sample;
            uint32_t rng=0x85ebca6bu*(q+1);
            for(float &v:sample) {
                rng=1664525u*rng+1013904223u;
                int t=(uint64_t(rng)*nodes.size())>>32;
                v=to_bits*smith_waterman(p,reversed[t],op,ex)+4.61f-composition[q].length_term-composition[t].length_term;
            }
            std::sort(sample.begin(),sample.end());median[q]=sample[47];spread[q]=sample[86]-sample[47];
        }
        auto center=median,width=spread;
        std::nth_element(center.begin(),center.begin()+center.size()/2,center.end());
        std::nth_element(width.begin(),width.begin()+width.size()/2,width.end());
        float global_m=center[center.size()/2],global_w=std::max(1.f,width[width.size()/2]);
        Graph out(nodes.size());
        #pragma omp parallel
        {
            std::vector<float> previous(nodes.size());
            #pragma omp for schedule(dynamic,1)
            for(int q=0;q<(int)nodes.size();++q) {
                for(auto e:raw[q]) previous[e.id]=e.score;
                Profile p=book.pack(states[q]);
                auto scan=gapless_kernel<StateSeq>(p.byte_stride);
                for(int t=q+1;t<(int)nodes.size();++t) {
                    float len=composition[t].length_term+composition[q].length_term;
                    if(previous[t]<24 && scan(p,states[t])<ColumnBook::precision*(29.f+2.f*len)) continue;
                    int full=smith_waterman(p,states[t],op,ex);
                    float zero=.4f*global_m+.3f*(median[q]+median[t]);
                    float slope=std::clamp(global_w/(.52f*global_w+.24f*(spread[q]+spread[t])),.78f,1.3f);
                    float score=15.f+(to_bits*full+4.61f-len-zero)*slope;
                    if(score>=22) {
                        int reverse=smith_waterman(p,reversed[t],op,ex);
                        float null=15.f+(to_bits*reverse+4.61f-len-zero)*slope;
                        score-=.65f*std::max(0.f,null-17.f);
                    }
                    float support=.08f*std::clamp(previous[t]-20.f,0.f,30.f);
                    score=std::max(previous[t],score+support);
                    if(score>=22) out[q].push_back({t,score});
                }
                for(auto e:raw[q]) previous[e.id]=0;
            }
        }
        symmetrize(out);return out;
    }

};

struct HeapEntry {
    float score; int id;
    bool operator<(HeapEntry b) const { return score<b.score || (score==b.score && id>b.id); }
};
// The weakest edge bounds a chain's confidence, and each extra intermediate
// costs evidence. Expand only intermediates that have a convincing link.
static std::vector<float> propagate(const Graph &net,int q) {
    std::vector<float> best(net.size(),0);
    std::priority_queue<HeapEntry> open;
    best[q]=1.e6;
    for(Edge e:net[q]) {
        best[e.id]=e.score;
        if(e.score>=31) open.push({e.score,e.id});
    }
    int expanded=0;
    while(!open.empty() && expanded<384) {
        auto h=open.top();open.pop();
        if(best[h.id]>h.score) continue;
        ++expanded;
        for(auto e:net[h.id]) {
            if(e.score<26) break;
            float diff=std::abs(e.score-h.score);
            float next=std::min(e.score,h.score)-1.6f-4.f*std::log2(1.f+std::exp2(-.25f*diff));
            if(next>best[e.id]) {
                best[e.id]=next;
                if(next>=31) open.push({next,e.id});
            }
        }
    }
    std::vector<float> direct(net.size(),0);
    for(auto e:net[q]) direct[e.id]=e.score;
    for(size_t t=0;t<best.size();++t) if(best[t]>direct[t])
        best[t]=std::max(direct[t],best[t]+.17f*std::clamp(direct[t]-26.f,-18.f,10.f));
    best[q]=0; return best;
}

// Multiple paths through mutually similar proteins provide a second estimate
// of the evidence for a match. The degree factors downweight shared hubs.
struct Neighborhoods {
    Graph transition;
    std::vector<float> degree;
    float center,slope;
    explicit Neighborhoods(const Graph &g,float c=42.f,float s=3.5f):transition(g.size()),degree(g.size(),.05f),center(c),slope(s) {
        for(int i=0;i<(int)g.size();++i) for(auto e:g[i]) {
            if(e.score<std::max(22.f,c-6*s) || transition[i].size()>=512) break;
            float w=std::exp2(std::min(0.f,(e.score-c)/s));
            transition[i].push_back({e.id,w}); degree[i]+=w;
        }
        for(int i=0;i<(int)g.size();++i) for(auto &e:transition[i])
            e.score/=std::sqrt(degree[i]*degree[e.id]);
    }
    std::vector<float> walk_scores(int q) const {
        std::vector<float> cur(degree.size()),next(degree.size()),sum(degree.size());
        cur[q]=1;float weight=1;
        for(int step=0;step<5;++step) {
            std::fill(next.begin(),next.end(),0);
            for(int i=0;i<(int)cur.size();++i) if(cur[i]>1.e-5f)
                for(auto e:transition[i]) next[e.id]+=cur[i]*e.score;
            if(step) {
                for(size_t i=0;i<sum.size();++i) sum[i]+=weight*next[i];
                weight*=.75f;
            }
            next[q]=0;cur.swap(next);
        }
        for(size_t t=0;t<sum.size();++t)
            sum[t]=sum[t]>0 ? center+slope*std::log2(sum[t]*std::sqrt(degree[q]*degree[t])) : 0;
        return sum;
    }
    std::vector<float> rank(const Graph &g,int q) const {
        auto best=propagate(g,q),walks=walk_scores(q);
        for(size_t t=0;t<best.size();++t)
            best[t]=std::max(walks[t],best[t]+.28f*std::clamp(walks[t]-std::min(center,best[t]),-10.f,10.f));
        best[q]=0;return best;
    }
};

struct MultipleWalks {
    Graph edges;
    std::vector<Neighborhoods> scales;
    explicit MultipleWalks(const Graph &g):edges(g) {
        #pragma omp parallel for schedule(dynamic,8)
        for(int q=0;q<(int)g.size();++q) {
            std::vector<float> alternate(g.size());
            for(int i=0;i<std::min<int>(128,g[q].size());++i) {
                auto a=g[q][i];if(a.score<26) break;
                for(int j=0;j<std::min<int>(192,g[a.id].size());++j) {
                    auto b=g[a.id][j];if(b.score<26) break;
                    alternate[b.id]=std::max(alternate[b.id],std::min(a.score,b.score));
                }
            }
            for(auto &e:edges[q]) if(e.score>=26 && g[q].size()>2 && g[e.id].size()>2) {
                float supported=std::min({e.score,g[q][2].score,g[e.id][2].score,85.f});
                e.score-=.6f*std::clamp(supported-std::max(25.f,alternate[e.id])-3.f,0.f,14.f);
            }
            std::sort(edges[q].begin(),edges[q].end(),edge_better);
        }
        scales.emplace_back(edges,32,3);scales.emplace_back(edges,42,3.5f);
        scales.emplace_back(edges,56,4.3f);scales.emplace_back(edges,76,5);
    }
    std::vector<float> rank(int q) const {
        auto paths=propagate(edges,q);
        std::vector<float> multi(paths.size());
        for(auto &scale:scales) {
            auto v=scale.walk_scores(q);
            for(size_t t=0;t<v.size();++t) multi[t]=std::max(multi[t],v[t]);
        }
        for(size_t t=0;t<paths.size();++t)
            paths[t]=std::max(multi[t],paths[t]+.28f*std::clamp(multi[t]-std::min(76.f,paths[t]),-10.f,10.f));
        paths[q]=0;return paths;
    }
};

static Graph profile_neighbors(const Graph &g,float threshold,float direct_minimum=0) {
    Neighborhoods neighborhoods(g);
    Graph out(g.size());
    #pragma omp parallel for schedule(dynamic,4)
    for(int q=0;q<(int)g.size();++q) {
        auto scores=neighborhoods.rank(g,q);
        if(direct_minimum>0) {
            for(auto e:g[q]) {
                if(e.score<direct_minimum) break;
                if(scores[e.id]>=threshold) out[q].push_back({e.id,scores[e.id]});
            }
        } else {
            for(int t=0;t<(int)scores.size();++t) if(t!=q && scores[t]>=threshold) out[q].push_back({t,scores[t]});
        }
        std::sort(out[q].begin(),out[q].end(),edge_better);
    }
    return out;
}
