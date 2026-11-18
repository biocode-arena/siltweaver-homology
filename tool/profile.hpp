#pragma once
#include "core.hpp"

static constexpr float background[20]={
    .074f,.052f,.045f,.054f,.025f,.034f,.054f,.074f,.026f,.068f,
    .099f,.058f,.025f,.047f,.039f,.057f,.051f,.013f,.032f,.073f
};
struct Composition {
    std::array<float,20> freq{};
    float length_term=0;
    template<class Target> explicit Composition(const Target &s) {
        float n=32;
        for(int a=0;a<20;++a) freq[a]=n*background[a];
        for(Byte x:s) if(x<20) {++freq[x]; ++n;}
        for(float &v:freq) v/=n;
        length_term=std::log2((s.size()+20.)/190.);
    }
};
struct Calibration {
    std::array<float,20> moment{}, slope{};
    Calibration()=default;
    explicit Calibration(const Composition &c) {
        static const auto table=[] {
            std::array<std::array<float,20>,20> x{};
            for(int a=0;a<20;++a) for(int b=0;b<20;++b) x[a][b]=std::exp(.318f*matrix[a][b]);
            return x;
        }();
        for(int a=0;a<20;++a) for(int b=0;b<20;++b) {
            float w=c.freq[a]*table[a][b];
            moment[b]+=w; slope[b]+=w*matrix[a][b];
        }
    }
    explicit Calibration(const Profile &p) {
        static const auto table=[] {
            std::array<float,256> x{};
            for(int i=-128;i<128;++i) x[i+128]=std::exp(.318f*i);
            return x;
        }();
        float inv=1.f/std::max<size_t>(1,p.rows.size());
        for(auto &r:p.rows) for(int b=0;b<20;++b) {
            float w=inv*table[128+r[b]];
            moment[b]+=w; slope[b]+=w*r[b];
        }
    }
    float scale(const Composition &target) const {
        float m=0, deriv=0;
        for(int a=0;a<20;++a) {m+=target.freq[a]*moment[a]; deriv+=target.freq[a]*slope[a];}
        if(m<=1) return 1;
        // One Newton step on the ungapped moment equation, with a small
        // curvature correction for strongly biased residue compositions.
        return std::max(.48f,1.f-(m-1.f)/std::max(.12f,.318f*deriv-.8f*(m-1.f)));
    }
};
static inline float adjusted_bits(int raw,const Calibration &q,const Composition &qc,const Composition &t) {
    return 4.60824f+.385199f*raw*q.scale(t)-.9f*(qc.length_term+t.length_term);
}

struct Trace {
    Seq aligned;
    int matches=0,identical=0;
    std::vector<int> target_pos;
};
template<class Score> static Trace trace_symbols(const Seq &query,const Seq &t,Score score,int open=12,int extend=1) {
    Trace tr;
    const int m=query.size(),n=t.size();
    tr.aligned.resize(m,31);tr.target_pos.resize(m,-1);
    if(!m || !n || uint64_t(m)*n>40000000) return tr;
    thread_local std::vector<Byte> path;
    thread_local std::vector<int> hh,ee;
    path.resize(size_t(m)*n); hh.assign(n+1,0); ee.assign(n+1,0);
    int best=0,qi=0,tj=0;
    for(int i=1;i<=m;++i) {
        int diag=0,f=0;

        Byte *cell=&path[size_t(i-1)*n];
        for(int j=1;j<=n;++j) {
            int prev=hh[j];
            int eg=ee[j]-extend,eo=prev-open,fg=f-extend,fo=hh[j-1]-open;
            int e=std::max(eg,eo); f=std::max(fg,fo);
            int d=diag+score(i-1,j-1),h=std::max({0,d,e,f});
            cell[j-1]=Byte((h==0 ? 0 : (h==d ? 1 : (h==e ? 2 : 3))) |
                           ((eg>eo)<<2) | ((fg>fo)<<3));
            hh[j]=h; ee[j]=e; diag=prev;
            if(h>best) {best=h; qi=i; tj=j;}
        }
    }
    int state=0;
    while(qi && tj) {
        Byte b=path[size_t(qi-1)*n+tj-1];
        if(!state) state=b&3;
        if(!state) break;
        if(state==1) {
            --qi; --tj;
            tr.aligned[qi]=t[tj];tr.target_pos[qi]=tj; ++tr.matches;
            tr.identical+=(query[qi]==t[tj] && t[tj]<20); state=0;
        } else if(state==2) {--qi; state=(b&4)?2:0;}
        else {--tj; state=(b&8)?3:0;}
    }
    return tr;
}

static Trace trace_alignment(const Profile &p,const Seq &q,const Seq &t) {
    return trace_symbols(q,t,[&](int i,int j){return p.rows[i][t[j]];});
}

struct Edge {
    int id;
    float score;
};
static bool edge_better(const Edge &a,const Edge &b) {
    return a.score>b.score || (a.score==b.score && a.id<b.id);
}

using ProbVec=std::array<float,20>;
using Distribution=std::array<Byte,20>;
using Columns=std::vector<Distribution>;
struct Belief {Distribution observed;float depth;};
using Beliefs=std::vector<Belief>;
static Beliefs single_beliefs(const Seq &s) {
    Beliefs b(s.size());
    for(size_t i=0;i<s.size();++i) {if(s[i]<20) b[i].observed[s[i]]=255;b[i].depth=1;}
    return b;
}

static const std::array<ProbVec,20>& substitutions() {
    static const auto conditional=[]{
        std::array<ProbVec,20> x{};
        for(int a=0;a<20;++a) {
            float total=0;
            for(int b=0;b<20;++b) { x[a][b]=background[b]*std::exp(.318f*matrix[a][b]); total+=x[a][b]; }
            for(float &v:x[a]) v/=total;
        }
        return x;
    }();
    return conditional;
}
static Distribution single_emission(Byte x) {
    Distribution result;
    for(int a=0;a<20;++a) {
        float p=x<20 ? .36f*(int(x)==a)+.64f*substitutions()[x][a] : background[a];
        result[a]=std::lround(255*p);
    }
    return result;
}
static Columns single_columns(const Seq &s) {
    static const auto table=[] {
        std::array<Distribution,21> tbl{};
        for(int a=0;a<21;++a) tbl[a]=single_emission(a);
        return tbl;
    }();
    Columns c; c.reserve(s.size());
    for(Byte a:s) c.push_back(table[a]);
    return c;
}

struct Member { const Seq *seq; float score; int index=-1; };
template<class Align> static Profile fit_profile(const Seq &query,Align align,
                             const std::vector<Member> &hits,float inclusion,Columns *emission=nullptr,
                             Beliefs *belief=nullptr,const std::vector<Beliefs> *prior=nullptr) {
    if(belief) *belief=single_beliefs(query);
    std::vector<int> sources{-1};std::vector<float> reliability{1};
    if(emission) *emission=single_columns(query);
    std::vector<Trace> alignment;
    alignment.push_back({query,int(query.size()),int(query.size())});
    int count=0;
    while(count<(int)hits.size() && hits[count].score>=inclusion) ++count;
    const int take=std::min(count,72);
    for(int k=0;k<take;++k) {
        // Retain both close relatives and more distant, qualifying matches.
        int rank=(k<16 || count==take) ? k : 16+(k-16)*(count-16)/(take-16);
        auto &s=*hits[rank].seq;
        Trace fit=align(hits[rank]);
        if(fit.matches<12 || fit.matches<.16*std::min(s.size(),query.size())) continue;
        if(fit.identical>=.98*fit.matches && fit.matches>=.9*query.size()) continue;
        sources.push_back(hits[rank].index);
        reliability.push_back(.55f+.45f*std::clamp((hits[rank].score-inclusion)/12.f,0.f,1.f));
        alignment.push_back(std::move(fit));
    }
    if(alignment.size()==1) return Profile(query);
    int m=query.size(), n=alignment.size();
    using Counts=std::array<float,20>;
    std::vector<std::array<int,20>> copies(m);
    std::vector<int> kinds(m);
    for(auto &fit:alignment) for(int i=0;i<m;++i) {
        Byte a=fit.aligned[i];
        if(a<20 && ++copies[i][a]==1) ++kinds[i];
    }
    std::vector<float> weights(n);
    for(int k=0;k<n;++k) {
        float w=0; int covered=0;
        for(int i=0;i<m;++i) {
            Byte a=alignment[k].aligned[i];
            if(a<20) {w+=1.f/(kinds[i]*copies[i][a]); ++covered;}
        }
        weights[k]=reliability[k]*w/std::max(10,covered);
    }
    Profile p; p.rows.resize(m);
    for(int i=0;i<m;++i) {
        Counts obs{}, pseudo{};
        float total=0,sum_sq=0,inherited=0;
        for(int k=0;k<n;++k) {
            Byte a=alignment[k].aligned[i];
            if(a>=20) continue;
            float direct=weights[k];total+=direct;sum_sq+=direct*direct;
            if(prior && sources[k]>=0) {
                const auto &b=(*prior)[sources[k]][alignment[k].target_pos[i]];
                float part=.83f*std::max(0.f,(b.depth-1.f)/(b.depth+1.f));
                float transfer=direct*part;
                inherited+=transfer*std::min(16.f,b.depth-1.f);
                for(int x=0;x<20;++x) obs[x]+=transfer*(b.observed[x]/255.f);
                direct-=transfer;
            }
            obs[a]+=direct;
        }
        if(total<=weights[0]+.0001f || query[i]>=20) {
            std::copy_n(matrix[query[i]],21,p.rows[i].begin()); continue;
        }
        float eff=total*total/std::max(.00001f,sum_sq)+inherited/total;
        for(float &v:obs) v*=.86f/total;
        obs[query[i]]+=.14f;
        if(belief) {
            for(int x=0;x<20;++x) (*belief)[i].observed[x]=std::clamp(int(std::lround(255*obs[x])),0,255);
            (*belief)[i].depth=eff;
        }
        for(int a=0;a<20;++a) if(obs[a]) for(int b=0;b<20;++b) pseudo[b]+=obs[a]*substitutions()[a][b];
        if(emission) {
            float smooth=.64f/(1.f+.15f*std::sqrt(std::max(0.f,eff-1.f)));
            for(int b=0;b<20;++b)
                (*emission)[i][b]=std::lround(255*((1.f-smooth)*obs[b]+smooth*pseudo[b]));
        }
        float alpha=.58f*(std::sqrt(eff)-1.f)/(std::sqrt(eff)+1.5f);
        for(int b=0;b<20;++b) {
            float prob=(1-alpha)*pseudo[b]+alpha*obs[b];
            p.rows[i][b]=std::clamp(int(std::lround(std::log(prob/background[b])/.318f)),-16,18);
        }
        p.rows[i][20]=-2;
    }
    p.pack(); return p;
}

static Profile build_profile(const Seq &q,const Profile &aligner,const std::vector<Member> &hits,
                             float inclusion,Columns *emission=nullptr,Beliefs *belief=nullptr,
                             const std::vector<Beliefs> *prior=nullptr) {
    return fit_profile(q,[&](const Member &m){return trace_alignment(aligner,q,*m.seq);},
                       hits,inclusion,emission,belief,prior);
}
