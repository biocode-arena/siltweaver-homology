#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#if defined(__AVX2__)
#include <immintrin.h>
#endif
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>

using Byte = uint8_t;
using Seq = std::vector<Byte>;
using Row = std::array<int8_t, 21>;

static const char alphabet[] = "ARNDCQEGHILKMFPSTWYV";
static const int8_t matrix[21][21] = {
 { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0,-1},
 {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-1},
 {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3,-1},
 {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3,-1},
 { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-1},
 {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2,-1},
 {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2,-1},
 { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-1},
 {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3,-1},
 {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-1},
 {-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-1},
 {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2,-1},
 {-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-1},
 {-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-1},
 {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-1},
 { 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2,-1},
 { 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0,-1},
 {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-1},
 {-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-1},
 { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-1},
 {-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1}
};

struct Slice {
    const Byte *data; size_t count;
    Slice(const Seq &s):data(s.data()),count(s.size()) {}
    Slice(const Byte *p,size_t n):data(p),count(n) {}
    const Byte *begin() const {return data;}
    const Byte *end() const {return count ? data+count : data;}
    bool empty() const {return !count;}
    size_t size() const {return count;}
};
struct Protein {
    std::string id;
    Seq seq;
};

class FastaReader {
    std::ifstream file;
    std::string header, line;
    std::array<Byte,256> aa{};
public:
    explicit FastaReader(const char *path) : file(path) {
        if (!file) throw std::runtime_error(std::string("Cannot open ") + path);
        aa.fill(20);
        for (int i=0; i<20; ++i) aa[alphabet[i]] = aa[alphabet[i]+32] = i;
        const char *ambiguous="BZJUO", *canonical="NQLCK";
        for (int i=0; ambiguous[i]; ++i)
            aa[ambiguous[i]]=aa[ambiguous[i]+32]=aa[canonical[i]];
        while (std::getline(file,header) && (header.empty() || header.front()!='>')) {}
    }
    uint64_t position(uint64_t bytes) {
        auto at=file.tellg();
        return at==std::streampos(-1) ? bytes : static_cast<uint64_t>(at);
    }
    bool next(Protein &p) {
        if (header.empty()) return false;
        size_t first = header.find_first_not_of(" \t",1);
        if (first==std::string::npos) throw std::runtime_error("Empty FASTA identifier");
        p.id.assign(header,first,header.find_first_of(" \t\r",first)-first);
        p.seq.clear();
        header.clear();
        while (std::getline(file,line)) {
            if (!line.empty() && line[0]=='>') { header.swap(line); break; }
            for (unsigned char c:line) if (c>' ') p.seq.push_back(aa[c]);
        }
        return true;
    }
};

#ifdef __AVX2__
struct alignas(32) Word { __m256i x; };
#endif

struct Profile {
    std::vector<Row> rows;
#ifdef __AVX2__
    std::vector<Word> striped,bytes;
#else
    std::vector<int8_t> general;
#endif
    int stride = 0, byte_stride=0;
    static constexpr int bias=32;
    Profile() = default;
    explicit Profile(const Seq &s) {
        rows.resize(s.size());
        for (size_t i=0; i<s.size(); ++i) std::copy_n(matrix[s[i]],21,rows[i].begin());
        pack();
    }
    int length=0;
    template<class Getter> void pack_scores(int size,int symbols,Getter score) {
        length=size; stride=(size+15)/16; byte_stride=(size+31)/32;
#ifdef __AVX2__
        striped.resize(symbols*stride);
        bytes.resize(symbols*byte_stride);
        for(int a=0;a<symbols;++a) {
            for(int k=0;k<stride;++k) {
                alignas(32) int16_t v[16];
                for(int lane=0;lane<16;++lane) {
                    int i=k+lane*stride;
                    v[lane]=i<size ? score(i,a) : -100;
                }
                striped[a*stride+k].x=_mm256_load_si256((__m256i*)v);
            }
            for(int k=0;k<byte_stride;++k) {
                alignas(32) Byte v[32];
                for(int lane=0;lane<32;++lane) {
                    int i=k+lane*byte_stride;
                    v[lane]=i<size ? std::max(0,score(i,a)+bias) : 0;
                }
                bytes[a*byte_stride+k].x=_mm256_load_si256((__m256i*)v);
            }
        }
#else
        general.resize(size_t(symbols)*size);
        for(int a=0;a<symbols;++a) for(int i=0;i<size;++i) general[size_t(a)*size+i]=score(i,a);
#endif
    }
    void pack() {
        pack_scores(rows.size(),21,[&](int i,int a)->int{return rows[i][a];});
    }
    int score_at(int i,int a) const {
#ifdef __AVX2__
        auto &v=striped[a*stride+i%stride].x;
        alignas(32) int16_t values[16];
        _mm256_store_si256((__m256i*)values,v);
        return values[i/stride];
#else
        return general[size_t(a)*length+i];
#endif
    }

};

#ifdef __AVX2__
static inline __m256i shift_word(__m256i v) {
    return _mm256_alignr_epi8(v, _mm256_permute2x128_si256(v,v,0x08), 14);
}

#endif

template<class Target> static int sw_scalar(const Profile &q, const Target &s, int open=12, int extend=1) {
    std::vector<int> h(q.length+1),e(h.size());
    int best=0;
    for (auto a:s) {
        int diag=0, f=0;
        for (size_t i=1; i<h.size(); ++i) {
            int up=h[i];
            h[i]=std::max({0,diag+q.score_at(i-1,a),e[i],f});
            e[i]=std::max(h[i]-open,e[i]-extend);
            f=std::max(h[i]-open,f-extend);
            diag=up;
            best=std::max(best,h[i]);
        }
    }
    return best;
}

#ifdef __AVX2__
// Each lane covers one consecutive piece of the query. A second sweep
// carries a deletion across the boundary between adjacent pieces.
template<class Target> static int sw_word(const Profile &q, const Target &s, int open=12, int extend=1) {
    const int n=q.stride;
    if (!n || s.empty()) return 0;
    thread_local std::vector<Word> scratch;
    scratch.resize(2*n);
    std::memset(scratch.data(),0,2*n*sizeof(Word));
    Word *h=scratch.data(), *e=h+n;
    __m256i zero=_mm256_setzero_si256(), top=zero;
    const __m256i op=_mm256_set1_epi16(open), ex=_mm256_set1_epi16(extend);
    for (auto a:s) {
        const Word *p=q.striped.data()+a*n;
        __m256i f=zero, d=shift_word(h[n-1].x);
        for (int i=0; i<n; ++i) {
            __m256i v=_mm256_adds_epi16(d,p[i].x);
            v=_mm256_max_epi16(_mm256_max_epi16(v,e[i].x),f);
            d=h[i].x; h[i].x=v;
            top=_mm256_max_epi16(top,v);
            __m256i gap=_mm256_subs_epu16(v,op);
            e[i].x=_mm256_max_epi16(_mm256_subs_epu16(e[i].x,ex),gap);
            f=_mm256_max_epi16(_mm256_subs_epu16(f,ex),gap);
        }
        for (int lane=1; lane<16; ++lane) {
            f=shift_word(f);
            for (int i=0; i<n; ++i) {
                __m256i v=_mm256_max_epi16(h[i].x,f);
                h[i].x=v;
                f=_mm256_subs_epu16(f,ex);
                __m256i diff=_mm256_subs_epu16(f,_mm256_subs_epu16(v,op));
                if (_mm256_testz_si256(diff,diff)) goto done_carry;
            }
        }
        done_carry: ;
    }
    alignas(32) int16_t v[16];
    _mm256_store_si256((__m256i*)v,top);
    int best=*std::max_element(v,v+16);
    return best==32767 ? sw_scalar(q,s,open,extend) : best;
}

template<int Fixed,class Target> static int sw_byte(const Profile &q, const Target &s, int open=12, int extend=1) {
    const int n=Fixed ? Fixed : q.byte_stride;
    if(!n || s.empty()) return 0;
    Word fixed_space[2*(Fixed ? Fixed : 1)];
    Word *h;
    if constexpr(Fixed) h=fixed_space;
    else {
        thread_local std::vector<Word> scratch;
        scratch.resize(2*n);h=scratch.data();
    }
    std::memset(h,0,2*n*sizeof(Word));
    Word *e=h+n;
    const __m256i zero=_mm256_setzero_si256(), bias=_mm256_set1_epi8(Profile::bias);
    const __m256i op=_mm256_set1_epi8(open),ex=_mm256_set1_epi8(extend);
    __m256i top=zero;
    auto shift=[](__m256i v) {
        return _mm256_alignr_epi8(v,_mm256_permute2x128_si256(v,v,0x08),15);
    };
    for(auto a:s) {
        const Word *p=q.bytes.data()+a*n;
        __m256i f=zero, d=shift(h[n-1].x);
        for(int i=0;i<n;++i) {
            __m256i v=_mm256_subs_epu8(_mm256_adds_epu8(d,p[i].x),bias);
            v=_mm256_max_epu8(_mm256_max_epu8(v,e[i].x),f);
            d=h[i].x;h[i].x=v;top=_mm256_max_epu8(top,v);
            __m256i gap=_mm256_subs_epu8(v,op);
            e[i].x=_mm256_max_epu8(_mm256_subs_epu8(e[i].x,ex),gap);
            f=_mm256_max_epu8(_mm256_subs_epu8(f,ex),gap);
        }
        for(int lane=1;lane<32;++lane) {
            f=shift(f);
            for(int i=0;i<n;++i) {
                __m256i v=_mm256_max_epu8(h[i].x,f);
                h[i].x=v;
                f=_mm256_subs_epu8(f,ex);
                __m256i diff=_mm256_subs_epu8(f,_mm256_subs_epu8(v,op));
                if(_mm256_testz_si256(diff,diff)) goto done_byte_carry;
            }
        }
        done_byte_carry: ;
    }
    alignas(32) Byte v[32];
    _mm256_store_si256((__m256i*)v,top);
    int best=*std::max_element(v,v+32);
    return best>=255-Profile::bias ? sw_word(q,s,open,extend) : best;
}

template<class Target> static int smith_waterman(const Profile &q,const Target &t,int open=12,int extend=1) {
    using Fn=int(*)(const Profile&,const Target&,int,int);
    static const Fn f[]={sw_byte<0,Target>,sw_byte<1,Target>,sw_byte<2,Target>,sw_byte<3,Target>,
        sw_byte<4,Target>,sw_byte<5,Target>,sw_byte<6,Target>,sw_byte<7,Target>,sw_byte<8,Target>,
        sw_byte<9,Target>,sw_byte<10,Target>,sw_byte<11,Target>,sw_byte<12,Target>};
    return f[q.byte_stride<=12 ? q.byte_stride : 0](q,t,open,extend);
}
#else
template<class Target> static int smith_waterman(const Profile &q,const Target &t,int open=12,int extend=1) {
    return sw_scalar(q,t,open,extend);
}
#endif
