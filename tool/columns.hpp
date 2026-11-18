#pragma once
#include "context.hpp"
using StateSeq=std::vector<uint16_t>;

struct ColumnBook {
    static constexpr int per_aa=24, states=per_aa*20+1;
    static constexpr int precision=2,gap_open=24,gap_extend=1;
    static constexpr int dims=20+ContextModel::dims;
    using Feature=std::array<float,dims>;
    std::array<Feature,states> centers{};
    std::array<std::array<int8_t,states>,states> scores{};

    // Correct a column's probabilities for the slowly varying composition
    // along its own protein before comparing it with another column.
    template<class Visit>
    static void visit(const Columns &c,const std::vector<ContextModel::Latent> *env,Visit visit_one) {
        std::array<int,20> sums{};
        int left=0,right=0;
        Feature inv{};
        for(int i=0;i<(int)c.size();++i) {
            if((i&7)==0) {
                int lo=std::max(i-29,0), hi=std::min(i+37,int(c.size()));
                while(right<hi) {for(int a=0;a<20;++a) sums[a]+=c[right][a];++right;}
                while(left<lo) {for(int a=0;a<20;++a) sums[a]-=c[left][a];++left;}
                for(int a=0;a<20;++a) {
                    float local=sums[a]/(255.f*(right-left));
                    inv[a]=1.f/(255.f*std::sqrt(.62f*background[a]+.38f*local));
                }
            }
            Feature f;
            int dom=0;
            for(int a=0;a<20;++a) {
                f[a]=c[i][a]*inv[a];
                if(c[i][a]>c[i][dom]) dom=a;
            }
            for(int k=20;k<dims;++k) f[k]=env ? (*env)[i][k-20] : 0;
            visit_one(i,dom,f);
        }
    }
    static float distance(const Feature &a,const Feature &b) {
        float d=0;
        #pragma omp simd reduction(+:d)
        for(int x=0;x<20;++x) {float v=a[x]-b[x];d+=v*v;}
        for(int x=20;x<dims;++x) {float v=a[x]-b[x];d+=.065f*v*v;}
        return d;
    }
    uint16_t closest(int dom,const Feature &f) const {
        int lo=dom*per_aa, best=lo;
        float smallest=distance(f,centers[lo]);
        for(int k=1;k<per_aa;++k) {
            float d=distance(f,centers[lo+k]);
            if(d<smallest) {smallest=d;best=lo+k;}
        }
        return best;
    }
    ColumnBook(const std::vector<Columns> &cols,const LocalContexts *context) {
        std::array<float,states> freq{};
        size_t total=0;
        for(auto &c:cols) total+=c.size();
        size_t stride=std::max<size_t>(1,total/140000), offset=0;
        std::array<std::vector<Feature>,20> samples;
        for(size_t i=0;i<cols.size();++i) {
            auto &c=cols[i];
            visit(c,context?&context->position[i]:nullptr,[&](int i,int dom,const Feature &v) {
                if((offset+i)%stride==0) samples[dom].push_back(v);
            });
            offset+=c.size();
        }
        #pragma omp parallel for schedule(dynamic,1)
        for(int a=0;a<20;++a) {
            auto &sample=samples[a];
            int lo=a*per_aa;
            if(sample.empty()) continue;
            centers[lo]=sample[0];
            std::vector<float> nearest(sample.size(),1.e20f);
            for(int k=1;k<per_aa;++k) {
                for(size_t j=0;j<sample.size();++j)
                    nearest[j]=std::min(nearest[j],distance(sample[j],centers[lo+k-1]));
                centers[lo+k]=sample[std::max_element(nearest.begin(),nearest.end())-nearest.begin()];
            }
            for(int rep=0;rep<8;++rep) {
                std::array<Feature,per_aa> sums{};
                int counts[per_aa]={};
                for(auto &x:sample) {
                    int k=closest(a,x)-lo;
                    for(int j=0;j<dims;++j) sums[k][j]+=x[j];
                    ++counts[k];
                }
                for(int k=0;k<per_aa;++k) if(counts[k])
                    for(int j=0;j<dims;++j) centers[lo+k][j]=sums[k][j]/counts[k];
                if(rep==7) for(int k=0;k<per_aa;++k) freq[lo+k]=counts[k];
            }
        }
        float nf=std::accumulate(freq.begin(),freq.end(),0.f)+states;
        for(auto &v:freq) v=(v+1.f)/nf;
        std::vector<float> odds(states*states);
        std::array<float,states> goal{},scale{},next{};
        for(int i=0;i<states;++i) for(int j=0;j<states;++j) {
            float base=std::inner_product(centers[i].begin(),centers[i].begin()+20,centers[j].begin(),0.f);
            base=std::max(.01f,base);goal[i]+=freq[j]*base;
            float context_term=context ? context->model.log_odds(centers[i].data()+20,centers[j].data()+20) : 0;
            odds[i*states+j]=base*std::exp(.38f*context_term);
        }
        scale.fill(1.f);
        for(int r=0;r<12;++r) {
            for(int i=0;i<states;++i) {
                float sum=0;
                #pragma omp simd reduction(+:sum)
                for(int j=0;j<states;++j) sum+=freq[j]*odds[i*states+j]*scale[j];
                next[i]=std::sqrt(scale[i]*goal[i]/sum);
            }
            scale=next;
        }
        for(int i=0;i<states;++i) for(int j=0;j<states;++j) {
            float odds_ratio=odds[i*states+j]*scale[i]*scale[j];
            scores[i][j]=i==states-1 || j==states-1 ? -2*precision :
                std::clamp(int(std::lround(precision*(std::log(odds_ratio)-.05f)/.318f)),-16*precision,20*precision);
        }
    }
    StateSeq encode(const Columns &c,const Seq &original,const std::vector<ContextModel::Latent> *env) const {
        StateSeq s(c.size());
        visit(c,env,[&](int i,int dom,const Feature &f) {
            s[i]=original[i]<20 ? closest(dom,f) : uint16_t(states-1);
        });
        return s;
    }

    Profile pack(const StateSeq &s) const {
        Profile q;
        q.pack_scores(s.size(),states,[&](int i,int a)->int{return scores[s[i]][a];});
        return q;
    }
};

struct ColumnSpace {
    ColumnBook book;
    std::vector<StateSeq> states,reversed;
    ColumnSpace(const std::vector<Columns> &cols,const std::vector<Protein> &nodes,const LocalContexts *context=nullptr)
        :book(cols,context),states(nodes.size()),reversed(nodes.size()) {
        #pragma omp parallel for schedule(dynamic,8)
        for(int i=0;i<(int)nodes.size();++i) {
            states[i]=book.encode(cols[i],nodes[i].seq,context?&context->position[i]:nullptr);
            reversed[i].assign(states[i].rbegin(),states[i].rend());
        }
    }
};
#ifdef __AVX2__
// Ungapped local alignment has only a diagonal predecessor. For common
// query lengths the compiler can keep the entire rolling row in registers.
template<int N,class Target> static int gapless_fixed(const Profile &q,const Target &t) {
    __m256i h[N];
    const __m256i zero=_mm256_setzero_si256(), bias=_mm256_set1_epi8(Profile::bias);
    __m256i best=zero;
    for(int k=0;k<N;++k) h[k]=zero;
    for(auto a:t) {
        const Word *col=q.bytes.data()+size_t(a)*N;
        __m256i diag=_mm256_alignr_epi8(h[N-1],_mm256_permute2x128_si256(h[N-1],h[N-1],0x08),15);
        for(int k=0;k<N;++k) {
            __m256i cur=_mm256_subs_epu8(_mm256_adds_epu8(diag,col[k].x),bias);
            diag=h[k]; h[k]=cur; best=_mm256_max_epu8(best,cur);
        }
    }
    alignas(32) Byte b[32]; _mm256_store_si256((__m256i*)b,best);
    return *std::max_element(b,b+32);
}
template<class Target> static int gapless_general(const Profile &q,const Target &t) {
    thread_local std::vector<Word> h;
    int n=q.byte_stride;
    if(!n) return 0;
    h.resize(n);std::memset(h.data(),0,n*sizeof(Word));
    const __m256i bias=_mm256_set1_epi8(Profile::bias);
    __m256i best=_mm256_setzero_si256();
    for(auto a:t) {
        const Word *col=q.bytes.data()+size_t(a)*n;
        __m256i last=h[n-1].x;
        __m256i d=_mm256_alignr_epi8(last,_mm256_permute2x128_si256(last,last,0x08),15);
        for(int k=0;k<n;++k) {
            __m256i cur=_mm256_subs_epu8(_mm256_adds_epu8(d,col[k].x),bias);
            d=h[k].x;h[k].x=cur;best=_mm256_max_epu8(best,cur);
        }
    }
    alignas(32) Byte b[32]; _mm256_store_si256((__m256i*)b,best);
    return *std::max_element(b,b+32);
}
template<class Target> using GaplessFn=int(*)(const Profile&,const Target&);
template<class Target=Seq> static GaplessFn<Target> gapless_kernel(int stride) {
    static const GaplessFn<Target> f[]={gapless_general<Target>,gapless_fixed<1,Target>,gapless_fixed<2,Target>,
        gapless_fixed<3,Target>,gapless_fixed<4,Target>,gapless_fixed<5,Target>,gapless_fixed<6,Target>,
        gapless_fixed<7,Target>,gapless_fixed<8,Target>,gapless_fixed<9,Target>,gapless_fixed<10,Target>,
        gapless_fixed<11,Target>,gapless_fixed<12,Target>,gapless_fixed<13,Target>,gapless_fixed<14,Target>,
        gapless_fixed<15,Target>,gapless_fixed<16,Target>};
    return stride<17 ? f[stride] : gapless_general<Target>;
}

#else
template<class Target> static int portable_gapless(const Profile &q,const Target &t) {
    thread_local std::vector<int> h;
    h.assign(q.length+1,0);int best=0;
    for(auto a:t) {
        const int8_t *column=q.general.data()+size_t(a)*q.length;
        #pragma omp simd reduction(max:best)
        for(int i=q.length;i>0;--i) {h[i]=std::max(0,h[i-1]+column[i-1]);best=std::max(best,h[i]);}
    }
    return std::min(best,255-Profile::bias);
}
template<class Target=Seq> static auto gapless_kernel(int) {return &portable_gapless<Target>;}
#endif
