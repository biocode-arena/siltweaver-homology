#pragma once
#include "network.hpp"
#include "cohort.hpp"
#include <memory>
#include <filesystem>

struct Variant {
    Seq sequence;
    Profile profile;
    Calibration cal;
    float confidence;
};
struct Model {
    Profile raw,profile;
    Composition comp;
    Calibration raw_cal,cal;
    bool enriched=false;
    std::vector<Variant> variants;
    Model(const Seq &s,Profile fitted):raw(s),profile(std::move(fitted)),
          comp(s),raw_cal(comp),cal(profile),enriched(raw.rows!=profile.rows) {}
    void refit(Profile p) {
        profile=std::move(p);cal=Calibration(profile);enriched=(raw.rows!=profile.rows);
    }
};
#ifdef __AVX2__
struct alignas(32) BandTables {__m256i low,high;};
static std::vector<BandTables> band_tables(const Profile &left,const Profile &right) {
    std::vector<BandTables> tables(left.length);
    for(int i=0;i<left.length;++i) {
        alignas(32) Byte lo[32]{},hi[32]{};
        for(int k=0;k<2;++k) {
            const Row &r=k ? right.rows[i] : left.rows[i];
            for(int a=0;a<16;++a) lo[16*k+a]=r[a]+Profile::bias;
            for(int a=16;a<21;++a) hi[16*k+a-16]=r[a]+Profile::bias;
        }
        tables[i]={_mm256_load_si256((__m256i*)lo),_mm256_load_si256((__m256i*)hi)};
    }
    return tables;
}
struct BandTarget {
    std::vector<Byte> low,high;
    void prepare(const Seq &s) {
        low.assign(s.size()+64,128);high.assign(s.size()+64,128);
        for(size_t i=0;i<s.size();++i) {
            low[32+i]=s[i]<16 ? s[i] : 128;
            high[32+i]=s[i]>=16 ? s[i]-16 : 128;
        }
    }
};
static inline int byte_max(__m256i v) {
    __m128i a=_mm_max_epu8(_mm256_castsi256_si128(v),_mm256_extracti128_si256(v,1));
    a=_mm_max_epu8(a,_mm_srli_si128(a,8));a=_mm_max_epu8(a,_mm_srli_si128(a,4));
    a=_mm_max_epu8(a,_mm_srli_si128(a,2));a=_mm_max_epu8(a,_mm_srli_si128(a,1));
    return _mm_extract_epi8(a,0);
}
// Follow an affine-gap corridor in both directions from a seed. Within
// each half-register a horizontal prefix maximum considers every possible
// gap opening. All surviving paths are descendants of the central anchor.
template<int dir>
static int band_side(const std::vector<BandTables> &tables,const BandTarget &t,int n,int qi,int tj,int needed) {
    constexpr int base=64;
    const __m256i zero=_mm256_setzero_si256(), op=_mm256_set1_epi8(12), one=_mm256_set1_epi8(1);
    const __m256i bias=_mm256_set1_epi8(Profile::bias);
    const __m128i reverse=_mm_setr_epi8(15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0);
    __m256i h=_mm256_broadcastsi128_si256(_mm_slli_si128(_mm_cvtsi32_si128(base),8)),e=zero,top=h;
    int steps=dir>0 ? std::min(int(tables.size())-qi,n-tj+8) : std::min(qi+1,tj+9);
    for(int k=0;k<steps;++k,qi+=dir,tj+=dir) {
        int pos=32+tj-(dir>0?8:7);
        __m256i key0=_mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i*)(t.low.data()+pos)));
        __m256i key1=_mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i*)(t.high.data()+pos)));
        __m256i sub=_mm256_or_si256(_mm256_shuffle_epi8(tables[qi].low,key0),_mm256_shuffle_epi8(tables[qi].high,key1));
        if constexpr(dir<0) sub=_mm256_shuffle_epi8(sub,_mm256_broadcastsi128_si256(reverse));
        __m256i d=_mm256_subs_epu8(_mm256_adds_epu8(h,sub),bias);
        __m256i v=_mm256_max_epu8(e,_mm256_andnot_si256(_mm256_cmpeq_epi8(h,zero),d));
        __m256i p=_mm256_max_epu8(v,_mm256_subs_epu8(_mm256_slli_si256(v,1),one));
        p=_mm256_max_epu8(p,_mm256_subs_epu8(_mm256_slli_si256(p,2),_mm256_set1_epi8(2)));
        p=_mm256_max_epu8(p,_mm256_subs_epu8(_mm256_slli_si256(p,4),_mm256_set1_epi8(4)));
        p=_mm256_max_epu8(p,_mm256_subs_epu8(_mm256_slli_si256(p,8),_mm256_set1_epi8(8)));
        h=_mm256_max_epu8(v,_mm256_subs_epu8(_mm256_slli_si256(p,1),op));
        top=_mm256_max_epu8(top,h);
        e=_mm256_srli_si256(_mm256_max_epu8(_mm256_subs_epu8(h,op),_mm256_subs_epu8(e,one)),1);
        if((k&7)==7) {
            int best=byte_max(top);
            if(best-base>=needed || best-byte_max(h)>=23) return best-base;
        }
    }
    return byte_max(top)-base;
}
static int band_score(const std::vector<BandTables> &tables,const BandTarget &t,int n,int qi,int tj,int needed) {
    int pivot=std::min({4,int(tables.size())-qi-1,n-tj-1});
    qi+=pivot;tj+=pivot;
    int right=band_side<1>(tables,t,n,qi,tj,needed);
    return right>=needed ? right : right+band_side<-1>(tables,t,n,qi-1,tj-1,needed-right);
}

struct PackedScores {
    std::array<std::vector<uint32_t>,3> plane;
    explicit PackedScores(const Profile &p) {
        for(auto &v:plane) v.resize(p.length+48,0x55555555u);
        for(int i=0;i<p.length;++i) for(int bank=0;bank<3;++bank) {
            uint32_t val=0;
            for(int a=0;a<8;++a) {
                int code=bank*8+a;
                unsigned field=code<21 ? std::clamp(5+int(p.rows[i][code]),0,15) : 5;
                val|=field<<(4*a);
            }
            plane[bank][i+16]=val;
        }
    }
};
struct TargetLookup {
    __m256i shift[4],middle[4],high[4];
    explicit TargetLookup(const Byte *t) {
        for(int i=0;i<4;++i) {
            __m256i a=_mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i*)(t-12+8*i)));
            middle[i]=_mm256_cmpgt_epi32(a,_mm256_set1_epi32(7));
            high[i]=_mm256_cmpgt_epi32(a,_mm256_set1_epi32(15));
            shift[i]=_mm256_slli_epi32(_mm256_and_si256(a,_mm256_set1_epi32(7)),2);
        }
    }
    int centered(const PackedScores &q,int pos) const {
        __m256i v[4];
        for(int i=0;i<4;++i) {
            int offset=pos+4+8*i;
            __m256i a=_mm256_loadu_si256((const __m256i*)(q.plane[0].data()+offset));
            __m256i b=_mm256_loadu_si256((const __m256i*)(q.plane[1].data()+offset));
            __m256i c=_mm256_loadu_si256((const __m256i*)(q.plane[2].data()+offset));
            __m256i lut=_mm256_blendv_epi8(_mm256_blendv_epi8(a,b,middle[i]),c,high[i]);
            v[i]=_mm256_and_si256(_mm256_srlv_epi32(lut,shift[i]),_mm256_set1_epi32(15));
        }
        __m256i b=_mm256_packs_epi16(_mm256_packs_epi32(v[0],v[1]),_mm256_packs_epi32(v[2],v[3]));
        b=_mm256_permutevar8x32_epi32(b,_mm256_setr_epi32(0,4,1,5,2,6,3,7));
        b=_mm256_sub_epi8(b,_mm256_set1_epi8(5));
        const __m256i reverse_left=_mm256_setr_epi8(15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0,
                                                     0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15);
        b=_mm256_shuffle_epi8(b,reverse_left);
        b=_mm256_adds_epi8(b,_mm256_slli_si256(b,1));
        b=_mm256_adds_epi8(b,_mm256_slli_si256(b,2));
        b=_mm256_adds_epi8(b,_mm256_slli_si256(b,4));
        b=_mm256_adds_epi8(b,_mm256_slli_si256(b,8));
        b=_mm256_max_epi8(b,_mm256_setzero_si256());
        b=_mm256_max_epu8(b,_mm256_srli_si256(b,8));b=_mm256_max_epu8(b,_mm256_srli_si256(b,4));
        b=_mm256_max_epu8(b,_mm256_srli_si256(b,2));b=_mm256_max_epu8(b,_mm256_srli_si256(b,1));
        return _mm_extract_epi8(_mm256_castsi256_si128(b),0)+_mm_extract_epi8(_mm256_extracti128_si256(b,1),0);
    }
};
#else
struct BandTables {Row first,second;};
static std::vector<BandTables> band_tables(const Profile &a,const Profile &b) {
    std::vector<BandTables> rows(a.length);
    for(int i=0;i<a.length;++i) rows[i]={a.rows[i],b.rows[i]};
    return rows;
}
struct BandTarget {const Seq *seq=nullptr;void prepare(const Seq &s){seq=&s;}};
static int band_score(const std::vector<BandTables> &p,const BandTarget &target,int n,int qi,int tj,int need) {
    int d=tj-qi,best=0;
    std::array<int,17> old{},gap{};
    for(int i=std::max(0,-d-7);i<std::min(int(p.size()),n-d+8);++i) {
        int left_gap=0;
        for(int k=0;k<16;++k) {
            int j=i+d+k-8;
            int val=0;
            if(j>=0 && j<n) {
                int a=(*target.seq)[j];
                val=std::max({0,old[k]+std::max(p[i].first[a],p[i].second[a]),gap[k],left_gap});
            }
            left_gap=std::max(left_gap-1,val-12);old[k]=val;
            if(k) gap[k-1]=std::max(gap[k]-1,val-12);
            best=std::max(best,val);
        }
        gap[15]=0;if(best>=need) break;
    }
    return best;
}
struct PackedScores {const Profile *p;explicit PackedScores(const Profile &profile):p(&profile) {}};
struct TargetLookup {
    const Byte *target;explicit TargetLookup(const Byte *p):target(p) {}
    int centered(const PackedScores &p,int pos) const {
        int total=0;
        for(int direction:{-1,1}) {
            int begin=direction<0 ? 3 : 4,best=0,sum=0;
            for(int k=0;k<16;++k) {
                int j=begin+direction*k,i=pos+j;
                if(i>=0 && i<p.p->length && target[j]<21) sum+=std::clamp(int(p.p->rows[i][target[j]]),-5,10);
                best=std::max(best,sum);
            }
            total+=best;
        }
        return total;
    }
};
#endif
struct SeedUnit {
    int q;
    const Seq *seq;
    const Profile *p;
    bool variant;
    std::vector<BandTables> band;
    PackedScores packed;
};

static inline uint32_t eight_groups(const Byte *g) {
    uint64_t n;
    std::memcpy(&n,g,8);
#if defined(__BMI2__) && defined(__AVX2__)
    return uint32_t(_pext_u64(n,0x0f0f0f0f0f0f0f0fULL));
#else
    uint32_t r=0;
    for(unsigned i=0;i<8;++i) r|=uint32_t(g[i]&15)<<(4*i);
    return r;
#endif
}
static inline uint64_t flank_code(const Byte *g,int span) {
    return uint64_t(eight_groups(g-8)) | (uint64_t(eight_groups(g+span))<<32);
}
struct Posting {uint64_t flank; unsigned unit,pos;};
struct Location {unsigned unit,pos;};
struct PostList {
    std::vector<uint64_t> signatures;
    std::vector<Location> locations;
    void resize(size_t n) {signatures.resize(n);locations.resize(n);}
    void write(size_t i,Posting p) {signatures[i]=p.flank;locations[i]={p.unit,p.pos};}
    template<class Visit> void matching(unsigned begin,unsigned end,uint64_t flank,int cutoff,Visit visit) const {
        if(cutoff<=0) {for(unsigned i=begin;i<end;++i) visit(locations[i]);return;}
        unsigned i=begin;
#ifdef __AVX2__
        const __m256i target=_mm256_set1_epi64x(flank), zero=_mm256_setzero_si256();
        const __m256i four_bits=_mm256_set1_epi8(15), limit=_mm256_set1_epi64x(cutoff-1);
        for(;i+4<=end;i+=4) {
            __m256i sign=_mm256_loadu_si256((const __m256i*)(signatures.data()+i));
            __m256i diff=_mm256_xor_si256(sign,target);
            __m256i lo=_mm256_cmpeq_epi8(_mm256_and_si256(diff,four_bits),zero);
            __m256i hi=_mm256_cmpeq_epi8(_mm256_andnot_si256(four_bits,diff),zero);
            __m256i matches=_mm256_sad_epu8(_mm256_sub_epi8(zero,_mm256_add_epi8(lo,hi)),zero);
            __m256i ok=_mm256_or_si256(_mm256_cmpgt_epi64(matches,limit),_mm256_cmpeq_epi64(sign,_mm256_set1_epi64x(-1)));
            unsigned lanes=_mm256_movemask_pd(_mm256_castsi256_pd(ok));
            while(lanes) {int lane=__builtin_ctz(lanes);lanes&=lanes-1;visit(locations[i+lane]);}
        }
#endif
        for(;i<end;++i) {
            uint64_t diff=flank^signatures[i];diff|=diff>>1;diff|=diff>>2;
            if(signatures[i]==UINT64_MAX || __builtin_popcountll(~diff&0x1111111111111111ULL)>=cutoff) visit(locations[i]);
        }
    }
};
struct WordRef {unsigned key,location;};
struct Choice {Byte group; int score;};

struct ShortWords {
    std::vector<unsigned> offsets;
    PostList postings;
    void build(const std::vector<WordRef> &words,const std::vector<Posting> &locations,
               unsigned bins,unsigned maximum) {
        offsets.resize(bins+1);
        std::vector<WordRef> unique;
        unsigned unit=UINT32_MAX,pos=0,previous[48],count=0;
        for(auto w:words) {
            const Posting &h=locations[w.location];
            if(unit!=h.unit || pos!=h.pos) {unit=h.unit;pos=h.pos;count=0;}
            unsigned k=w.key%bins;
            if(std::find(previous,previous+count,k)!=previous+count) continue;
            if(count<48) previous[count++]=k;
            unique.push_back({k,w.location}); ++offsets[k+1];
        }
        for(unsigned k=0;k<bins;++k) if(offsets[k+1]>maximum) offsets[k+1]=0;
        std::partial_sum(offsets.begin(),offsets.end(),offsets.begin());
        postings.resize(offsets.back());
        auto next=offsets;
        for(auto w:unique) if(offsets[w.key]<offsets[w.key+1]) postings.write(next[w.key]++,locations[w.location]);
    }
};

class NeighborhoodIndex {
public:
    static constexpr unsigned radix=13;
    Pattern shape;
    std::vector<unsigned> offsets;
    PostList postings;

    ShortWords short3,short4,short5;
    struct Prefix {unsigned begin,metadata;};
    std::vector<Prefix> prefixes;
    inline unsigned key(const Byte *s) const {
        const auto &p=shape.p;
        unsigned k=s[p[0]]+radix*(s[p[1]]+radix*(s[p[2]]+radix*s[p[3]]));
        if(shape.weight>=5) k+=28561u*s[p[4]];
        if(shape.weight==6) k+=371293u*s[p[5]];
        return k;
    }
    NeighborhoodIndex(const std::vector<SeedUnit> &units,Pattern shape_,int neighbors,int short_limit,bool sparse=false)
        :shape(shape_) {
        unsigned powers[6]={1,13,169,2197,28561,371293};
        unsigned bins=powers[shape.weight-1]*radix;
        offsets.resize(bins+1);
        std::vector<Posting> windows;
        std::vector<WordRef> words;
        for(unsigned u=0;u<units.size();++u) {
            auto &unit=units[u];
            if(sparse && unit.variant) continue;
            const Seq &s=*unit.seq;auto &prof=*unit.p;
            int n=s.size();
            std::vector<Byte> rawbuf(n+32,14),topbuf(n+32,14);
            Byte *raw=rawbuf.data()+16,*top=topbuf.data()+16;
            std::vector<std::array<Choice,3>> choices(n);
            for(int i=0;i<n;++i) {
                raw[i]=reduced[s[i]];
                int group_scores[radix];std::fill_n(group_scores,radix,-100);
                for(int a=0;a<20;++a) {
                    int g=reduced[a], val=4*prof.rows[i][a]+(a==s[i]);
                    group_scores[g]=std::max(group_scores[g],val);
                }
                for(int k=0;k<3;++k) {
                    int g=std::max_element(group_scores,group_scores+radix)-group_scores;
                    choices[i][k]={Byte(g),group_scores[g]}; group_scores[g]=-100;
                }
                top[i]=choices[i][0].group;
            }
            for(int i=0;i+shape.span<=n;i+=sparse && n>=96 ? 2 : 1) {
                int unknown=0;
                for(int j=0;j<shape.weight;++j) unknown+=(raw[i+shape.p[j]]>=radix);
                if(unknown) continue;
                unsigned rawkey=key(raw+i),topkey=key(top+i);
                unsigned loc=windows.size();
                windows.push_back({n<26 ? UINT64_MAX : flank_code(top+i,shape.span),u,unsigned(i)});
                auto add=[&](unsigned k,unsigned w){words.push_back({k,w});++offsets[k+1];};
                add(topkey,loc);
                if(rawkey!=topkey) {
                    unsigned v=windows.size();
                    windows.push_back({n<26 ? UINT64_MAX : flank_code(raw+i,shape.span),u,unsigned(i)});
                    add(rawkey,v);
                }
                if(unit.variant || neighbors<=1) continue;
                struct Alt {int drop; unsigned diff; int pos;};
                std::array<Alt,18> alt{};
                int count=0;
                for(int j=0;j<shape.weight;++j) {
                    auto &c=choices[i+shape.p[j]];
                    for(int a=1;a<3;++a) {
                        int drop=c[0].score-c[a].score;
                        if(drop>21) continue;
                        alt[count++]={drop, unsigned(int(c[a].group)-int(c[0].group))*powers[j],j};
                    }
                }
                std::sort(alt.begin(),alt.begin()+count,[](const Alt &a,const Alt &b) {
                    return a.drop<b.drop || (a.drop==b.drop && a.diff<b.diff);
                });
                int kept=1;
                for(int k=0;k<count && kept<neighbors;++k) {
                    unsigned code=topkey+alt[k].diff;
                    if(code!=rawkey) {add(code,loc);++kept;}
                    if(k && alt[k].pos!=alt[0].pos && alt[k].drop+alt[0].drop<=13 && kept<neighbors) {
                        code+=alt[0].diff;
                        if(code!=rawkey) {add(code,loc);++kept;}
                    }
                }
            }
        }
        short3.build(words,windows,2197,std::max(7,short_limit/2));
        short4.build(words,windows,28561,short_limit);
        short5.build(words,windows,371293,short_limit+short_limit/2);
        prefixes.resize(371293);
        for(unsigned k=0;k<prefixes.size();++k) {
            unsigned k3=k%2197,k4=k%28561;
            unsigned start=short3.offsets[k3],cnt=short3.offsets[k3+1]-start,level=0;
            if(!cnt) {start=short4.offsets[k4];cnt=short4.offsets[k4+1]-start;level=1;}
            if(!cnt) {start=short5.offsets[k];cnt=short5.offsets[k+1]-start;level=2;}
            prefixes[k]={start,(cnt<<2)|level};
        }
        std::vector<unsigned>().swap(short3.offsets);
        std::vector<unsigned>().swap(short4.offsets);
        std::vector<unsigned>().swap(short5.offsets);
        std::partial_sum(offsets.begin(),offsets.end(),offsets.begin());
        postings.resize(offsets.back());
        auto next=offsets;
        for(auto w:words) postings.write(next[w.key]++,windows[w.location]);
    }
};

static inline int window_pssm(const Profile &p,int i,const Seq &s,int j,int span,int drop) {
    int core=0;
    const Row *rows=p.rows.data()+i;
    const Byte *a=s.data()+j;
    for(int k=0;k<span;++k) core+=rows[k][a[k]];
    int sum=0,best=0,n=std::min({i,j,38});
    for(int k=1;k<=n;++k) {
        sum+=rows[-k][a[-k]];best=std::max(best,sum);
        if(best-sum>=drop) break;
    }
    core+=best;sum=best=0;
    n=std::min({p.length-i,int(s.size())-j,span+45});
    for(int k=span;k<n;++k) {
        sum+=rows[k][a[k]];best=std::max(best,sum);
        if(best-sum>=drop) break;
    }
    return core+best;
}
struct Anchor {int qp=0,tp=0,unit=-1,score=0;bool verified=false;};
struct StreamScratch {
    unsigned stamp=0;
    std::vector<unsigned> marked,weak_stamp;
    std::vector<Anchor> anchor,weak;
    std::vector<int> ids;
    std::vector<Byte> reduced_buf,padded;
    std::vector<unsigned> unknown;
    BandTarget band_target;
    std::vector<float> direct,via,votes;
    explicit StreamScratch(size_t n):marked(n),weak_stamp(n),anchor(n),weak(n),direct(n),via(n),votes(n) {}
    void clear() {
        for(auto q:ids) {direct[q]=0;via[q]=0;votes[q]=0;}
        ids.clear();++stamp;
        if(!stamp) {std::fill(marked.begin(),marked.end(),0);stamp=1;}
    }
};
static inline void find_words(const Seq &s,const NeighborhoodIndex &index,const Byte *red,
                              const std::vector<SeedUnit> &units,StreamScratch &work,
                              int cutoff,int min_flanks,int stride=1,int phase=0) {
    int span=index.shape.span;
    unsigned limit=std::max(100u,unsigned(units.size()/6));
    const auto &p=index.shape.p;
    const PostList *small[3]={&index.short3.postings,&index.short4.postings,&index.short5.postings};
    for(int j=phase;j+span<=(int)s.size();j+=stride) {
        if(!work.unknown.empty() && work.unknown[j+span]!=work.unknown[j]) continue;
        unsigned k=red[j+p[0]]+13u*(red[j+p[1]]+13u*(red[j+p[2]]+13u*(red[j+p[3]]+13u*red[j+p[4]])));
        if(k>=371293) continue;
        auto short_word=index.prefixes[k];
        unsigned lo=short_word.begin,hi=lo+(short_word.metadata>>2),level=short_word.metadata&3;
        const PostList *list=small[level];
        int word_span=p[2+level]+1;
        if(lo==hi) {
            k+=371293u*red[j+p[5]];
            if(k+1>=index.offsets.size()) continue;
            lo=index.offsets[k];hi=index.offsets[k+1];
            if(lo==hi || hi-lo>limit) continue;
            list=&index.postings;word_span=span;
        }
        uint64_t flank=flank_code(red+j,span);
        TargetLookup target(work.padded.data()+16+j);
        list->matching(lo,hi,flank,s.size()<26 ? 0 : min_flanks,[&](Location loc) {
            auto &unit=units[loc.unit];int q=unit.q;
            bool seen=work.marked[q]==work.stamp;
            if(seen) {
                auto old=work.anchor[q];
                int diagonal=j-int(loc.pos);
                if(old.verified || (old.score>=65 && s.size()<2*unit.seq->size()+192) ||
                   (std::abs(old.tp-old.qp-diagonal)<=2 && std::abs(old.qp-int(loc.pos))<22)) return;
            }
            int value=target.centered(unit.packed,loc.pos);
            if(value<cutoff-12) return;
            bool paired=false;
            if(!seen && value<cutoff && value>=cutoff-11) {
                if(work.weak_stamp[q]==work.stamp) {
                    const auto &old=work.weak[q];
                    int gap=int(loc.pos)-old.qp,advance=j-old.tp;
                    paired=std::abs(gap)>=14 && std::abs(gap)<=160 && std::abs(advance-gap)<=4+std::abs(gap)/14;
                    if(paired) value=std::max(value,old.score);
                }
                if(work.weak_stamp[q]!=work.stamp || value>=work.weak[q].score || std::abs(j-work.weak[q].tp)>48) {
                    work.weak_stamp[q]=work.stamp;
                    work.weak[q]={int(loc.pos),j,int(loc.unit),value};
                }
            }
            if(!paired && value<cutoff-7) return;
            if(value<cutoff || seen) value=window_pssm(*unit.p,loc.pos,s,j,word_span,14);
            if((value<cutoff && !paired) || (seen && value<=work.anchor[q].score)) return;
            if(!seen) {work.marked[q]=work.stamp;work.ids.push_back(q);}
            work.anchor[q]={int(loc.pos),j,int(loc.unit),value};
        });
    }
}
static std::pair<int,int> target_window(int len,int qlen,Anchor h) {
    int margin=std::max(64,std::min(320,qlen/3));
    int lo=std::clamp(h.tp-h.qp-margin,0,len);
    int hi=std::clamp(h.tp+(qlen-h.qp)+margin,lo,len);
    if(len<=2*qlen+128) return {0,len};
    return {lo,hi};
}
static float bottleneck(float a,float b) {
    float d=std::abs(a-b);
    return std::min(a,b)-4.f*std::log2(1.f+std::exp2(-.25f*d));
}

static float score_target(const Model &m,Slice window,const Composition &whole,bool use_variants,
                          float floor) {
    Composition target=whole;
    if(window.size()+32<.80*(190.f*std::exp2(whole.length_term)-20.f)) {
        target=Composition(window);target.length_term=whole.length_term;
    }
    int raw=smith_waterman(m.raw,window);
    float first=adjusted_bits(raw,m.raw_cal,m.comp,target);
    float score=first;
    if(m.enriched) {
        int aligned=smith_waterman(m.profile,window);
        float refined=adjusted_bits(aligned,m.cal,m.comp,target);
        score=std::max(first,refined+.07f*std::clamp(first-22.f,0.f,24.f));
    }
    if(use_variants) for(auto &v:m.variants) {
        if(v.confidence<score-2) continue;
        float b=adjusted_bits(smith_waterman(v.profile,window),v.cal,m.comp,target);
        float inferred=bottleneck(b,v.confidence)-2.5f+.12f*std::clamp(score-25.f,-15.f,12.f);
        score=std::max(score,inferred);
    }
    if(score>=floor && (score<150 || m.cal.scale(target)<.91f)) {
        thread_local Seq rev;
        rev.assign(std::make_reverse_iterator(window.end()),std::make_reverse_iterator(window.begin()));
        float null=adjusted_bits(smith_waterman(m.profile,rev),m.cal,m.comp,target);
        if(m.enriched && first+2>=score)
            null=std::max(null,adjusted_bits(smith_waterman(m.raw,rev),m.raw_cal,m.comp,target));
        score-=.66f*std::max(0.f,null-19.f);
    }
    return score;
}

struct Observation {int q,t,lo,hi;float bits;int qp=0,tp=0;};
struct PriorHit {unsigned target; int qp,tp;float score;};
struct Replay {unsigned target,q;int qp,tp;};
struct Example {uint64_t hash;float score;Seq seq;};
struct Samples {
    std::array<std::vector<Example>,10> bands;
    void add(const Seq &s,int lo,int hi,float score,float threshold) {
        if(lo>=hi) return;
        int bin=score<threshold-4 ? 0 : score<threshold ? 1 :
                2+std::clamp(int(3.3f*std::log2(score/threshold)),0,7);
        auto &pool=bands[bin];
        uint64_t h=1469598103934665603ull;
        for(int i=lo;i<hi;++i) h=(h^s[i])*1099511628211ull;
        h^=h>>30; h*=0xbf58476d1ce4e5b9ull;h^=h>>27;
        for(auto &e:pool) if(e.hash==h) {e.score=std::max(e.score,score);return;}
        if(pool.size()<(bin<2 ? 28u : 16u)) pool.push_back({h,score,Seq(s.begin()+lo,s.begin()+hi)});
        else {
            auto worst=std::max_element(pool.begin(),pool.end(),[](auto &a,auto &b){return a.hash<b.hash;});
            if(h<worst->hash) *worst={h,score,Seq(s.begin()+lo,s.begin()+hi)};
        }
    }
};

static std::vector<Member> trusted_examples(const Samples &set,float threshold) {
    std::vector<Member> strong,weak;
    for(int k=0;k<10;++k) for(auto &x:set.bands[k])
        (k<2 ? weak : strong).push_back({&x.seq,x.score});
    if(weak.empty()) return strong;
    std::vector<Member> pool=weak;
    std::sort(strong.begin(),strong.end(),[](auto &a,auto &b){return a.score>b.score;});
    int nseed=std::min<int>(32,strong.size());
    for(int i=0;i<nseed;++i) pool.push_back(strong[i*strong.size()/nseed]);
    Graph g(pool.size()+1);
    std::vector<Composition> comp;std::vector<Calibration> cal;
    for(auto &h:pool) {comp.emplace_back(*h.seq);cal.emplace_back(comp.back());}
    for(int i=0;i<(int)pool.size();++i) {
        g[0].push_back({i+1,pool[i].score});g[i+1].push_back({0,pool[i].score});
        if(i>=(int)weak.size()) continue;
        Profile p(*pool[i].seq);auto screen=gapless_kernel(p.byte_stride);
        for(int j=i+1;j<(int)pool.size();++j) {
            if(screen(p,*pool[j].seq)<30) continue;
            int s=smith_waterman(p,*pool[j].seq);
            float b=adjusted_bits(s,cal[i],comp[i],comp[j]);
            if(b<30) continue;
            g[i+1].push_back({j+1,b});g[j+1].push_back({i+1,b});
        }
    }
    for(auto &r:g) std::sort(r.begin(),r.end(),edge_better);
    auto score=Neighborhoods(g).rank(g,0);
    for(size_t i=0;i<weak.size();++i) if(score[i+1]>=threshold-.75f) {
        weak[i].score=score[i+1];strong.push_back(weak[i]);
    }
    return strong;
}

static void choose_variants(Model &m,const Seq &query,const std::vector<Member> &hits,float sufficient) {
    struct Option {Seq aligned;float score,identity;};
    std::vector<Option> pool;
    int take=std::min<int>(80,hits.size());
    for(int k=0;k<take;++k) {
        auto &h=hits[k*hits.size()/take];
        if(h.score<sufficient) continue;
        auto tr=trace_alignment(m.profile,query,*h.seq);
        if(tr.matches<std::max<int>(22,.5*query.size())) continue;
        pool.push_back({std::move(tr.aligned),h.score,float(tr.identical)/tr.matches});
    }
    std::vector<Seq> centers;
    std::vector<float> confidence;
    for(int round=0;round<3;++round) {
        int best=-1;float most=0;
        for(int k=0;k<(int)pool.size();++k) {
            const auto &v=pool[k];
            if(v.identity>.85f) continue;
            auto distance=[&](const Seq &s) {
                int diff=0;
                for(size_t i=0;i<s.size();++i) diff+=v.aligned[i]<20 && v.aligned[i]!=s[i];
                return float(diff)/std::max<int>(1,query.size());
            };
            float d=distance(query);
            for(const Seq &rep:centers) d=std::min(d,distance(rep));
            d*=std::min(1.f,(v.score-sufficient+8.f)/24.f);
            if(d>most && d>(round==2 ? .29f : .16f)) {most=d;best=k;}
        }
        if(best<0) break;
        Seq center=pool[best].aligned;
        for(size_t i=0;i<center.size();++i) if(center[i]>=20) center[i]=query[i];
        centers.push_back(std::move(center));
        confidence.push_back(pool[best].score);
    }
    // Each selected relative defines a separate sequence profile. Use its
    // nearer neighbors in query coordinates so distinct groups can retain
    // alternative conserved residues at the same site.
    std::vector<std::vector<Member>> cluster(centers.size());
    for(auto &option:pool) {
        int nearest=-1;
        float best=std::max(.28f,option.identity+.025f);
        for(int k=0;k<(int)centers.size();++k) {
            int same=0,covered=0;
            for(size_t i=0;i<query.size();++i) if(option.aligned[i]<20) {
                ++covered;same+=option.aligned[i]==centers[k][i];
            }
            float identity=float(same)/std::max(1,covered);
            if(identity>best) {best=identity;nearest=k;}
        }
        if(nearest>=0) cluster[nearest].push_back({&option.aligned,option.score});
    }
    for(int k=0;k<(int)centers.size();++k) {
        auto &center=centers[k];
        auto align=[&](const Member &h) {
            Trace tr;tr.aligned=*h.seq;
            for(size_t i=0;i<center.size();++i) if(tr.aligned[i]<20) {
                ++tr.matches;tr.identical+=center[i]==tr.aligned[i];
            }
            return tr;
        };
        Profile p=fit_profile(center,align,cluster[k],sufficient);
        Calibration cal(p);
        m.variants.push_back({std::move(center),std::move(p),cal,confidence[k]});
    }
}

static void stream_search(const char *query,const char *database,const char *output,int threads) {
    omp_set_dynamic(0); omp_set_num_threads(threads);
    FastaReader qr(query);Protein item,first;
    std::unordered_map<std::string,int> known;
    std::vector<Protein> nodes;
    std::vector<std::pair<std::string,int>> queries;
    while(qr.next(item)) {
        auto [it,fresh]=known.emplace(std::string(item.seq.begin(),item.seq.end()),nodes.size());
        queries.emplace_back(item.id,it->second);
        if(fresh) nodes.push_back(std::move(item));
    }
    if(nodes.empty()) throw std::runtime_error("Empty query FASTA");
    Network net(nodes);
    double started=omp_get_wtime(),tic=started;
    net.direct_search();
    std::vector<Columns> cols;
    net.make_profiles(net.raw,35,&cols,false);
    LocalContexts contexts(nodes,net.raw);
    ColumnSpace colspace(cols,nodes,&contexts);
    Graph links=net.profile_graph(colspace);
    net.make_profiles(links,35,nullptr,true,&colspace);
    cols.clear();colspace.states.clear();colspace.reversed.clear();
    std::vector<Model> models; models.reserve(nodes.size());
    for(int q=0;q<(int)nodes.size();++q) models.emplace_back(nodes[q].seq,std::move(net.profiles[q]));
    struct QueryLink {int id;float score;int begin,end,delta;};
    std::vector<std::vector<QueryLink>> bridge(nodes.size());
    std::unique_ptr<ColumnSpace> updated_space;
    std::vector<StateSeq> final_states(nodes.size());
    std::vector<Columns> final_emissions;
    std::fprintf(stderr,"Query comparisons %.2fs\n",omp_get_wtime()-tic);
    uint64_t residues=0;unsigned database_count=0;
    std::vector<std::vector<PriorHit>> early(nodes.size());std::vector<Replay> replay;
    uint64_t input_bytes=std::filesystem::file_size(database);
    float inclusion=std::max(31.,std::log2(160.*std::max<uint64_t>(1,input_bytes))+6.);
    std::vector<Samples> samples(nodes.size());
    std::vector<std::vector<NamedHit>> result(nodes.size());
    std::vector<float> retained_floor(nodes.size());
    std::vector<Cohort> cohorts(nodes.size());float final_floor=0;
    for(int pass=0;pass<2;++pass) {
        tic=omp_get_wtime();
        std::vector<SeedUnit> units;std::vector<int> primary(nodes.size());
        for(int q=0;q<(int)nodes.size();++q) {
            primary[q]=units.size();units.push_back({q,&nodes[q].seq,&models[q].profile,false,band_tables(models[q].raw,models[q].profile),PackedScores(models[q].profile)});
            if(pass) for(auto &v:models[q].variants) units.push_back({q,&v.sequence,&v.profile,true,band_tables(v.profile,models[q].profile),PackedScores(v.profile)});
        }
        std::vector<NeighborhoodIndex> indices;
        indices.emplace_back(units,Pattern{0,1,3,5,6,8},pass?8:4,pass?58:25);
        if(pass) indices.emplace_back(units,Pattern{0,2,4,7,9,10},8,34);
        if(pass) indices.emplace_back(units,Pattern{0,3,5,8,11,14},5,40,true);
        float report=pass ? std::clamp(float(std::log2(190.*std::max<uint64_t>(1,residues))-4.5),22.f,39.f) : inclusion-9.f;
        if(pass) final_floor=report-.9f;
        std::fprintf(stderr,"Seed tables %d %.2fs\n",pass+1,omp_get_wtime()-tic);
        FastaReader db(database);Protein p;
        std::vector<std::vector<Observation>> local(threads);
        std::vector<StreamScratch> work;
        for(int i=0;i<threads;++i) work.emplace_back(nodes.size());
        uint64_t pairs=0,processed=0;unsigned ordinal=0;size_t replay_at=0;
        int effort=0;uint64_t last_check=0;double last_time=0;
        const double scan_start=omp_get_wtime();
        const unsigned block_limit=std::clamp(24000000u/unsigned(nodes.size()),1024u,16384u);
        while(true) {
            std::vector<Protein> block;
            size_t letters=0;
            while(letters<4000000 && block.size()<block_limit && db.next(p)) {
                letters+=p.seq.size();block.push_back(std::move(p));
            }
            if(block.empty()) break;
            if(!pass) {residues+=letters;if(first.id.empty()) first=block.front();}
            std::vector<size_t> replay_start(block.size()+1,replay_at);
            if(pass) {
                for(size_t t=0;t<block.size();++t) {
                    while(replay_at<replay.size() && replay[replay_at].target==ordinal+t) ++replay_at;
                    replay_start[t+1]=replay_at;
                }
            }
            #pragma omp parallel reduction(+:pairs)
            {
                int tid=omp_get_thread_num();
                auto &ws=work[tid];auto &hits=local[tid];hits.clear();
                #pragma omp for schedule(dynamic,8)
                for(int t=0;t<(int)block.size();++t) {
                    ws.clear();
                    const Seq &s=block[t].seq;
                    ws.reduced_buf.assign(s.size()+48,15);
                    ws.padded.assign(s.size()+48,23);std::copy(s.begin(),s.end(),ws.padded.begin()+16);
                    Byte *r=ws.reduced_buf.data()+16;
                    bool ambiguous=false;
                    for(size_t i=0;i<s.size();++i) {r[i]=reduced[s[i]];ambiguous|=s[i]>=20;}
                    ws.unknown.clear();
                    if(ambiguous) {
                        ws.unknown.resize(s.size()+1);ws.unknown[0]=0;
                        for(size_t i=0;i<s.size();++i) ws.unknown[i+1]=ws.unknown[i]+(s[i]>=20);
                    }
                    for(size_t z=replay_start[t];z<replay_start[t+1];++z) {
                        auto h=replay[z];ws.marked[h.q]=ws.stamp;ws.ids.push_back(h.q);
                        ws.anchor[h.q]={h.qp,h.tp,primary[h.q],0,true};
                    }
                    for(size_t k=0;k<indices.size();++k) {
                        int stride=1;
                        if(s.size()>=45 && effort) {
                            if(!pass) stride=effort+1;
                            else if(effort==1) stride=k==0 ? 1 : 2;
                            else if(effort==2) stride=k==2 ? 4 : 2;
                            else if(effort==3) stride=int(k)+3;
                            else stride=2*effort-3+2*int(k);
                        }
                        int phase=(unsigned(t)+ordinal+k)%stride;
                        find_words(s,indices[k],r,units,ws,
                            pass ? 29+int((report-24)*.55f)+effort : 34+int((inclusion-35)*.25f),3,stride,phase);
                    }
                    if(s.size()<32) {
                        auto it=known.find(std::string(s.begin(),s.end()));
                        if(it!=known.end() && ws.marked[it->second]!=ws.stamp) {
                            int q=it->second;
                            ws.ids.push_back(q);ws.marked[q]=ws.stamp;ws.anchor[q]={0,0,primary[q],0,true};
                        }
                    }
                    if(ws.ids.empty()) continue;
                    Composition tc(s);ws.band_target.prepare(s);size_t direct_count=ws.ids.size();
                    for(size_t z=0;z<direct_count;++z) {
                        int q=ws.ids[z];auto h=ws.anchor[q];
                        float len=models[q].comp.length_term+tc.length_term;
                        float goal=std::max(report,std::min(67.f,retained_floor[q]-10.f));
                        int need=std::max(1,int(std::ceil((goal-(pass?6.5f:8.f)+len-4.61f)/.3852f)));
                        int estimate=h.verified ? need : h.score>=need+2 ? h.score : band_score(units[h.unit].band,ws.band_target,s.size(),h.qp,h.tp,need);
                        float band_bits=4.61f+.3852f*estimate-len;
                        if(estimate<need) {
                            ws.direct[q]=std::min(band_bits,report-5.f);continue;
                        }
                        auto [lo,hi]=target_window(s.size(),nodes[q].seq.size(),h);
                        float bits=score_target(models[q],Slice(s.data()+lo,hi-lo),tc,pass,report-2);
                        ++pairs;
                        if(!pass && bits>=report) hits.push_back({q,t,lo,hi,bits,h.qp,h.tp});
                        ws.direct[q]=bits;
                    }
                    if(!pass) continue;
                    for(size_t z=0;z<direct_count;++z) {
                        int q=ws.ids[z];float base=ws.direct[q];
                        if(base<report-1.f) continue;
                        int extra=0;
                        for(auto e:bridge[q]) {
                            if(e.score<report-1) break;
                            auto src=ws.anchor[q];
                            if(src.qp<e.begin-15 || src.qp>e.end+15) continue;
                            float bound=bottleneck(e.score,base)-2.f;
                            bool revisit=extra<5 && e.score>report+9 && base>report;
                            if(bound<report-5.f && !revisit) continue;
                            if(bound<ws.direct[e.id]-5.f) continue;
                            if(ws.marked[e.id]!=ws.stamp) {
                                if(bound<report-2.5f && !revisit) continue;
                                ws.ids.push_back(e.id);ws.marked[e.id]=ws.stamp;
                                ws.anchor[e.id]=src;
                                ws.anchor[e.id].qp=std::clamp(src.qp+e.delta,0,std::max(0,int(nodes[e.id].seq.size())-1));
                                ++extra;
                            }
                            if(bound>ws.via[e.id]) {
                                ws.votes[e.id]=1+ws.votes[e.id]*std::exp2((ws.via[e.id]-bound)/3.f);
                                ws.via[e.id]=bound;
                            } else ws.votes[e.id]+=std::exp2((bound-ws.via[e.id])/3.f);
                        }
                    }
                    for(size_t z=0;z<ws.ids.size();++z) {
                        int q=ws.ids[z];float bits=ws.direct[q];
                        if(z>=direct_count) {
                            auto [lo,hi]=target_window(s.size(),nodes[q].seq.size(),ws.anchor[q]);
                            bits=score_target(models[q],Slice(s.data()+lo,hi-lo),tc,true,report-2);
                            ++pairs;
                        }
                        if(ws.via[q]>0)
                            bits=std::max(bits,ws.via[q]+1.4f*std::log2(std::min(12.f,std::max(1.f,ws.votes[q])))+.18f*std::clamp(bits-28.f,-20.f,12.f));
                        if(bits>=report-4.f) {
                            auto [lo,hi]=target_window(s.size(),nodes[q].seq.size(),ws.anchor[q]);
                            hits.push_back({q,t,lo,hi,bits});
                        }
                    }
                }
            }
            for(auto &batch:local) for(auto &h:batch) {
                if(!pass) {
                    samples[h.q].add(block[h.t].seq,h.lo,h.hi,h.bits,inclusion);
                    auto &hints=early[h.q];
                    hints.push_back({ordinal+unsigned(h.t),h.qp,h.tp,h.bits});
                    if(hints.size()>=8192) {
                        std::nth_element(hints.begin(),hints.begin()+4096,hints.end(),
                            [](auto a,auto b){return a.score>b.score || (a.score==b.score && a.target<b.target);});
                        hints.resize(4096);
                    }
                }
                else {
                    cohorts[h.q].add(block[h.t],h.lo,h.hi,h.bits);
                    auto &row=result[h.q];
                    if(h.bits>=final_floor) row.push_back({h.bits,block[h.t].id});
                    if(row.size()>=8000) {
                        trim(row);
                        if(row.size()==4000)
                            retained_floor[h.q]=std::min_element(row.begin(),row.end(),[](auto &a,auto &b){return a.bits<b.bits;})->bits;
                    }
                }
            }
            ordinal+=block.size();processed+=letters;
            // For long scans, reserve time for verification and output. Keep
            // every database record eligible at each word-sampling density.
            if(input_bytes>=64000000 && effort<5 && processed-last_check>=12000000) {
                double wall=omp_get_wtime(), ratio=0;
                if(pass) {
                    double cap=database_count<=12000000u ? 7200. : 86400.;
                    double left=std::max(1.,.86*cap-(wall-started));
                    double rate=(wall-(last_check?last_time:scan_start))/(processed-last_check);
                    ratio=rate*(residues-processed)/left;
                } else {
                    double progress=std::min(1.,double(db.position(input_bytes))/input_bytes);
                    double expected_count=ordinal/std::max(1.e-9,progress);
                    double cap=expected_count<=12000000 ? 7200. : 86400.;
                    double total=(wall-scan_start)/std::max(1.e-9,progress);
                    ratio=total/(.26*cap);
                }
                if(ratio>1.05) effort=std::min(5,effort+1+(ratio>1.65));
                last_check=processed;last_time=wall;
            }
        }
        std::fprintf(stderr,"Database pass %d %.2fs, %llu aligned query-target pairs\n",
                     pass+1,omp_get_wtime()-tic,(unsigned long long)pairs);
        if(!pass) {
            if(!ordinal) throw std::runtime_error("Empty database FASTA");
            database_count=ordinal;
            for(unsigned q=0;q<early.size();++q) {
                auto &v=early[q];
                if(v.size()>4096) {
                    std::nth_element(v.begin(),v.begin()+4096,v.end(),
                        [](auto a,auto b){return a.score>b.score || (a.score==b.score && a.target<b.target);});
                    v.resize(4096);
                }
                for(auto h:v) replay.push_back({h.target,q,h.qp,h.tp});
            }
            early.clear();early.shrink_to_fit();
            std::sort(replay.begin(),replay.end(),[](auto a,auto b){
                return a.target<b.target || (a.target==b.target && a.q<b.q);
            });
            std::vector<Columns> emission(nodes.size());
            std::vector<Beliefs> belief(nodes.size());
            std::vector<std::vector<Member>> examples(nodes.size());
            #pragma omp parallel for schedule(dynamic,2)
            for(int q=0;q<(int)nodes.size();++q) {
                for(auto &band:samples[q].bands)
                    std::sort(band.begin(),band.end(),[](const auto &a,const auto &b){return a.hash<b.hash;});
                auto &db_hits=examples[q];
                db_hits=trusted_examples(samples[q],inclusion);
                auto members=db_hits;
                for(auto e:links[q]) {
                    if(e.score<35) break;
                    members.push_back({&nodes[e.id].seq,e.score,e.id});
                }
                std::sort(members.begin(),members.end(),[](auto &a,auto &b){return a.score>b.score;});
                auto &m=models[q];
                Profile combined=build_profile(nodes[q].seq,m.profile,members,31,&emission[q],&belief[q]);
                m.refit(std::move(combined));
            }
            contexts.extend(nodes,examples);
            updated_space=std::make_unique<ColumnSpace>(emission,nodes,&contexts);
            links=net.profile_graph(*updated_space);
            Neighborhoods neighborhoods(links);
            #pragma omp parallel for schedule(dynamic,2)
            for(int q=0;q<(int)nodes.size();++q) {
                auto scores=neighborhoods.rank(links,q);
                auto members=std::move(examples[q]);
                std::vector<Edge> candidates;
                for(int t=0;t<(int)scores.size();++t) if(q!=t && scores[t]>=30) {
                    if(nodes[t].seq.size()<2.5*nodes[q].seq.size() && nodes[q].seq.size()<2.5*nodes[t].seq.size())
                        candidates.push_back({t,scores[t]});
                    if(scores[t]>=35) members.push_back({&nodes[t].seq,scores[t],t});
                }
                std::sort(candidates.begin(),candidates.end(),edge_better);
                if(candidates.size()>96) candidates.resize(96);
                for(auto e:candidates) {
                    auto &a=updated_space->states[q],&b=updated_space->states[e.id];
                    Trace tr=trace_symbols(nodes[q].seq,nodes[e.id].seq,[&](int i,int j){
                        return updated_space->book.scores[a[i]][b[j]];
                    },ColumnBook::gap_open,ColumnBook::gap_extend);
                    if(tr.matches<12) continue;
                    int lo=a.size(),hi=0,delta=0;
                    for(int i=0;i<(int)a.size();++i) if(tr.target_pos[i]>=0) {
                        lo=std::min(lo,i);hi=i;delta+=tr.target_pos[i]-i;
                    }
                    bridge[q].push_back({e.id,e.score,lo,hi,delta/tr.matches});
                }
                std::sort(members.begin(),members.end(),[](auto &a,auto &b){return a.score>b.score;});
                auto &m=models[q];
                auto align=[&](const Member &h) {
                    if(h.index<0) return trace_alignment(m.profile,nodes[q].seq,*h.seq);
                    auto &a=updated_space->states[q],&b=updated_space->states[h.index];
                    return trace_symbols(nodes[q].seq,*h.seq,[&](int i,int j){
                        return updated_space->book.scores[a[i]][b[j]];
                    },ColumnBook::gap_open,ColumnBook::gap_extend);
                };
                Profile combined=fit_profile(nodes[q].seq,align,members,31,&emission[q],nullptr,&belief);
                m.refit(std::move(combined));
                choose_variants(m,nodes[q].seq,members,std::max(36.f,inclusion));
                final_states[q]=updated_space->book.encode(emission[q],nodes[q].seq,&contexts.position[q]);
            }
            final_emissions=std::move(emission);
            samples.clear();links.clear();net.raw.clear();contexts.position.clear();
            updated_space->states.clear();updated_space->reversed.clear();
        }
    }
    tic=omp_get_wtime();
    replay.clear();replay.shrink_to_fit();
    for(size_t q=0;q<nodes.size();++q) cohorts[q].finish(nodes[q].seq.size());
    TemplateMatches templates(nodes,final_emissions,cohorts,result,std::max(40.f,final_floor+8.f));
    BackgroundPanel control(updated_space->book,final_states,net.composition);
    #pragma omp parallel for schedule(dynamic,1)
    for(int q=0;q<(int)nodes.size();++q)
        rerank_cohort(cohorts[q],nodes[q].seq,models[q].profile,final_states[q],updated_space->book,contexts.model,control,control.queries[q],templates,q,final_floor,result[q]);
    std::fprintf(stderr,"Shortlist comparisons %.2fs\n",omp_get_wtime()-tic);
    if(std::all_of(result.begin(),result.end(),[](auto &v){return v.empty();}) && !first.id.empty()) {
        Composition target(first.seq);
        float bits=adjusted_bits(smith_waterman(models[0].raw,first.seq),models[0].raw_cal,models[0].comp,target);
        result[0].push_back({bits,first.id});
    }
    write_hits(output,queries,nodes,result,residues);
}
