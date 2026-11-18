#pragma once
#include "network.hpp"
#include "report.hpp"

struct Retained {
    std::string name;
    Seq region;
    float bits;
    unsigned length;
    uint64_t hash;
};
struct Cohort {
    static constexpr size_t near_cap=176,strong_cap=32;
    std::vector<Retained> near,strong;
    float low=0;
    static bool order(const Retained &a,const Retained &b) {
        return a.bits>b.bits || (a.bits==b.bits && a.name<b.name);
    }
    void trim_near(size_t limit) {
        std::sort(near.begin(),near.end(),order);
        std::unordered_set<std::string> names;
        size_t kept=0;
        for(size_t i=0;i<near.size() && kept<limit;++i) if(names.insert(near[i].name).second) {
            if(i!=kept) near[kept]=std::move(near[i]);
            ++kept;
        }
        near.resize(kept);
        low=kept==limit ? near.back().bits : 0;
    }
    void finish(size_t length) {
        trim_near(std::clamp<size_t>(44000/std::max<size_t>(1,length),24,near_cap));
        std::sort(strong.begin(),strong.end(),[](auto &a,auto &b){return a.hash<b.hash;});
        size_t anchors=std::clamp<size_t>(9000/std::max<size_t>(1,length),6,strong_cap);
        if(strong.size()>anchors) strong.resize(anchors);
    }
    void add(const Protein &t,int lo,int hi,float bits) {
        if(hi<=lo) return;
        if(bits<75) {
            if(bits<low) return;
            near.push_back({t.id,Seq(t.seq.begin()+lo,t.seq.begin()+hi),bits,unsigned(t.seq.size()),0});
            if(near.size()>=2*near_cap) trim_near(near_cap);
        } else {
            uint64_t hash=1469598103934665603ull;
            for(int i=lo;i<hi;++i) hash=(hash^t.seq[i])*1099511628211ull;
            hash^=hash>>29;hash*=0xbf58476d1ce4e5b9ull;hash^=hash>>31;
            for(auto &s:strong) if(s.hash==hash) {
                if(bits>s.bits || (bits==s.bits && t.id<s.name)) {
                    s.name=t.id;s.bits=bits;s.length=t.seq.size();
                }
                return;
            }
            auto it=std::max_element(strong.begin(),strong.end(),[](auto &a,auto &b){return a.hash<b.hash;});
            if(strong.size()==strong_cap && hash>=it->hash) return;
            Retained hit{t.id,Seq(t.seq.begin()+lo,t.seq.begin()+hi),bits,unsigned(t.seq.size()),hash};
            if(strong.size()<strong_cap) strong.push_back(std::move(hit)); else *it=std::move(hit);
        }
    }
};

struct TemplateMatches {
    const std::vector<Protein> &queries;
    const std::vector<Columns> &columns;
    std::unordered_map<std::string,std::vector<Edge>> hits;
    TemplateMatches(const std::vector<Protein> &q,const std::vector<Columns> &c,
                    const std::vector<Cohort> &cohorts,const std::vector<std::vector<NamedHit>> &result,float floor)
            :queries(q),columns(c) {
        for(auto &co:cohorts) {
            for(auto &h:co.near) hits.try_emplace(h.name);
            for(auto &h:co.strong) hits.try_emplace(h.name);
        }
        for(int q=0;q<(int)result.size();++q) for(const auto &hit:result[q]) {
            if(hit.bits<floor) continue;
            auto it=hits.find(hit.id);
            if(it==hits.end()) continue;
            auto &row=it->second;
            if(row.size()>=8 && hit.bits<=row.back().score) continue;
            auto same=std::find_if(row.begin(),row.end(),[&](auto e){return e.id==q;});
            if(same!=row.end()) same->score=std::max(same->score,hit.bits);
            else row.push_back({q,hit.bits});
            std::sort(row.begin(),row.end(),edge_better);
            if(row.size()>8) row.resize(8);
        }
    }
    void transfer(Columns &cols,const Seq &s,const Profile &raw,const std::string &target,int query) const {
        const auto &sources=hits.at(target);
        if(sources.empty()) return;
        std::vector<ProbVec> sum;
        std::vector<float> weights;
        int used=0;
        for(auto e:sources) {
            if(e.id==query) continue;
            const Seq &other=queries[e.id].seq;
            Trace tr;
            auto exact=std::search(other.begin(),other.end(),s.begin(),s.end());
            if(exact!=other.end()) {
                tr.matches=s.size();tr.identical=tr.matches;tr.target_pos.resize(s.size());
                std::iota(tr.target_pos.begin(),tr.target_pos.end(),int(exact-other.begin()));
            } else {
                if(gapless_kernel(raw.byte_stride)(raw,other)<26) continue;
                tr=trace_alignment(raw,s,other);
            }
            if(tr.matches<16 || tr.matches<.24f*std::min(s.size(),other.size()) || tr.identical<.22f*tr.matches) continue;
            if(sum.empty()) {sum.resize(s.size());weights.assign(s.size(),0);}
            float identity=float(tr.identical)/tr.matches;
            float weight=std::clamp(4.f*(identity-.13f),.35f,3.f);
            if(identity>.95f) weight=12.f;
            for(int i=0;i<(int)s.size();++i) {
                int j=tr.target_pos[i];
                if(j<0 || other[j]>=20) continue;
                float w=weight*(other[j]==s[i] ? 1.f : .52f);
                auto &c=columns[e.id][j];
                for(int a=0;a<20;++a) sum[i][a]+=w*c[a];
                weights[i]+=w;
            }
            if(++used==3 || identity>.985f) break;
        }
        for(size_t i=0;i<weights.size();++i) if(weights[i]>0) {
            float w=std::min(1.f,5.f/weights[i]);
            for(int a=0;a<20;++a) cols[i][a]=std::lround((cols[i][a]+w*sum[i][a])/(1.f+w*weights[i]));
        }
    }
};

struct NullFit { float median,width; };
struct BackgroundPanel {
    static constexpr size_t cap=24;
    std::vector<Profile> reversed;
    std::vector<float> lengths;
    std::vector<NullFit> queries;
    NullFit global{15,3.5f};
    NullFit measure(const StateSeq &s,float len) const {
        constexpr float unit=.375f/ColumnBook::precision;
        std::array<float,cap> sample;
        int n=reversed.size();
        if(n<6) return global;
        for(int i=0;i<n;++i) {
            int raw=smith_waterman(reversed[i],s,ColumnBook::gap_open,ColumnBook::gap_extend);
            sample[i]=unit*raw+4.61f-len-lengths[i];
        }
        std::sort(sample.begin(),sample.begin()+n);
        return {sample[n/2],sample[9*n/10]-sample[n/2]};
    }
    BackgroundPanel(const ColumnBook &book,const std::vector<StateSeq> &states,const std::vector<Composition> &comp) {
        std::vector<int> order;
        for(int i=0;i<(int)states.size();++i)
            if(states[i].size()>=32 && states[i].size()<=768) order.push_back(i);
        uint32_t rng=0x1ef039abu;
        size_t count=std::min(cap,order.size());
        for(size_t i=0;i<count;++i) {
            rng=1664525u*rng+1013904223u;
            size_t k=i+((uint64_t(rng)*(order.size()-i))>>32);
            std::swap(order[i],order[k]);
            int q=order[i];
            reversed.emplace_back(book.pack(StateSeq(states[q].rbegin(),states[q].rend())));
            lengths.push_back(comp[q].length_term);
        }
        queries.resize(states.size());
        #pragma omp parallel for schedule(dynamic,8)
        for(int q=0;q<(int)states.size();++q) queries[q]=measure(states[q],comp[q].length_term);
        std::vector<float> med,width;
        for(auto fit:queries) {med.push_back(fit.median);width.push_back(fit.width);}
        int mid=med.size()/2;
        std::nth_element(med.begin(),med.begin()+mid,med.end());
        std::nth_element(width.begin(),width.begin()+mid,width.end());
        global={med[mid],std::max(1.f,width[mid])};
    }
    float adjusted(int forward,int reverse,float length,NullFit a,NullFit b) const {
        float zero=.50f*global.median+.25f*(a.median+b.median);
        float slope=std::clamp(global.width/(.64f*global.width+.18f*(a.width+b.width)),.80f,1.22f);
        constexpr float unit=.375f/ColumnBook::precision;
        float score=15.f+(unit*forward+4.61f-length-zero)*slope;
        float null=15.f+(unit*reverse+4.61f-length-zero)*slope;
        return score-.65f*std::max(0.f,null-17.f);
    }
};

static void rerank_cohort(Cohort &cohort,const Seq &query,const Profile &pssm,const StateSeq &query_states,
                          const ColumnBook &book,const ContextModel &context,const BackgroundPanel &control,NullFit qfit,const TemplateMatches &templates,int query_id,float floor,
                          std::vector<NamedHit> &results) {
    if(cohort.near.empty()) return;
    auto &hits=cohort.near;
    for(auto &strong:cohort.strong) hits.push_back(std::move(strong));
    std::vector<Seq> seq{query};
    std::vector<float> base{0};
    std::vector<unsigned> full_length{unsigned(query.size())};
    std::vector<int> target_node;std::vector<const std::string *> target_names{nullptr};
    std::unordered_map<std::string,int> known;
    known.emplace(std::string(query.begin(),query.end()),0);
    for(auto &hit:hits) {
        // Restrict evidence shared through a target to the domain that
        // actually matched the query.
        Trace a=trace_alignment(pssm,query,hit.region);
        int first=hit.region.size(),last=-1;
        for(int j:a.target_pos) if(j>=0) {first=std::min(first,j);last=std::max(last,j);}
        int lo=0,hi=hit.region.size();
        if(last>=first && a.matches>=12) {lo=std::max(0,first-10);hi=std::min(hi,last+11);}
        auto [it,inserted]=known.emplace(std::string(hit.region.begin()+lo,hit.region.begin()+hi),seq.size());
        int id=it->second;target_node.push_back(id);
        if(inserted) {
            seq.emplace_back(hit.region.begin()+lo,hit.region.begin()+hi);
            base.push_back(hit.bits);full_length.push_back(hit.length);target_names.push_back(&hit.name);
        } else base[id]=std::max(base[id],hit.bits);
    }
    if(seq.size()<2) return;
    const int n=seq.size();
    std::vector<Composition> comp;std::vector<Calibration> cal;
    std::vector<Profile> raw;raw.reserve(n);
    for(auto &s:seq) {comp.emplace_back(s);cal.emplace_back(comp.back());raw.emplace_back(s);}
    Graph peers(n);
    for(int i=1;i<n;++i) {
        auto gapless=gapless_kernel(raw[i].byte_stride);
        for(int j=i+1;j<n;++j) {
            if(gapless(raw[i],seq[j])<29+2*(comp[i].length_term+comp[j].length_term)) continue;
            int s=smith_waterman(raw[i],seq[j]);
            float b=adjusted_bits(s,cal[i],comp[i],comp[j]);
            if(b>=24.f) {peers[i].push_back({j,b});peers[j].push_back({i,b});}
        }
    }
    Profile qp=book.pack(query_states);
    constexpr int op=ColumnBook::gap_open,ex=ColumnBook::gap_extend;
    std::vector<StateSeq> states(n),reversed(n);
    std::vector<NullFit> fits(n); fits[0]=qfit;
    Graph refined(n);
    for(int i=1;i<n;++i) {
        auto &row=peers[i];
        std::sort(row.begin(),row.end(),edge_better);
        int good=0;
        while(good<(int)row.size() && row[good].score>=35.5f) ++good;
        Columns cols;
        if(good) {
            std::vector<Member> members;
            int count=std::min(good,10);
            for(int j=0;j<count;++j) {
                auto e=row[j*good/count];
                members.push_back({&seq[e.id],e.score});
            }
            build_profile(seq[i],raw[i],members,35.5f,&cols);
        } else cols=single_columns(seq[i]);
        templates.transfer(cols,seq[i],raw[i],*target_names[i],query_id);
        auto descriptor=ContextModel::describe(seq[i]);
        std::vector<ContextModel::Latent> env;env.reserve(seq[i].size());
        for(auto &x:descriptor) env.push_back(context.project(x));
        states[i]=book.encode(cols,seq[i],&env);
        reversed[i].assign(states[i].rbegin(),states[i].rend());
        fits[i]=control.measure(states[i],comp[i].length_term);
        float len=comp[0].length_term+std::log2((full_length[i]+20.f)/190.f);
        int f=smith_waterman(qp,states[i],op,ex),r=smith_waterman(qp,reversed[i],op,ex);
        float profile=control.adjusted(f,r,len,qfit,fits[i]);
        float b=std::max(base[i],profile+.07f*std::clamp(base[i]-22.f,0.f,24.f));
        refined[0].push_back({i,b});refined[i].push_back({0,b});
    }
    std::vector<float> previous(n);
    for(int i=1;i<n-1;++i) {
        for(auto e:peers[i]) previous[e.id]=e.score;
        Profile p=book.pack(states[i]);
        auto screen=gapless_kernel<StateSeq>(p.byte_stride);
        for(int j=i+1;j<n;++j) {
            float b=previous[j],len=comp[i].length_term+comp[j].length_term;
            if(b<85.f && (b>=26 || screen(p,states[j])>=ColumnBook::precision*(32.f+2.f*len))) {
                int f=smith_waterman(p,states[j],op,ex),r=smith_waterman(p,reversed[j],op,ex);
                float pp=control.adjusted(f,r,len,fits[i],fits[j]);
                b=std::max(b,pp+.06f*std::clamp(b-20.f,0.f,22.f));
            }
            if(b>=24) {refined[i].push_back({j,b});refined[j].push_back({i,b});}
        }
        for(auto e:peers[i]) previous[e.id]=0;
    }
    for(auto &row:refined) std::sort(row.begin(),row.end(),edge_better);
    Neighborhoods model(refined);
    auto scores=model.rank(refined,0);
    std::unordered_set<std::string> revised;
    for(size_t i=0;i<hits.size();++i) if(target_node[i]) revised.insert(hits[i].name);
    results.erase(std::remove_if(results.begin(),results.end(),[&](auto &h){return revised.count(h.id);}),results.end());
    for(size_t i=0;i<hits.size();++i) {
        int id=target_node[i];if(!id) continue;
        float b=scores[id];
        if(b>=floor) results.push_back({b,hits[i].name});
    }
}
