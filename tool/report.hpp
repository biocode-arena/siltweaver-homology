#pragma once
#include "core.hpp"
#include <string_view>
#include <unordered_set>

struct NamedHit {float bits; std::string id;};
static bool better(const NamedHit &a,const NamedHit &b) {
    return a.bits>b.bits || (a.bits==b.bits && a.id<b.id);
}
static void trim(std::vector<NamedHit> &r) {
    if(r.size()<=4000) return;
    std::nth_element(r.begin(),r.begin()+4000,r.end(),better);
    bool duplicated=false;
    {
        std::unordered_set<std::string_view> ids;
        ids.reserve(4000);
        for(size_t i=0;i<4000 && !duplicated;++i) duplicated=!ids.insert(r[i].id).second;
    }
    if(duplicated) {
        std::sort(r.begin(),r.end(),[](const NamedHit &a,const NamedHit &b) {
            return a.id<b.id || (a.id==b.id && a.bits>b.bits);
        });
        r.erase(std::unique(r.begin(),r.end(),[](const NamedHit &a,const NamedHit &b) {
            return a.id==b.id;
        }),r.end());
        if(r.size()<=4000) return;
        std::nth_element(r.begin(),r.begin()+4000,r.end(),better);
    }
    r.resize(4000);
}
static void write_hits(const char *output,const std::vector<std::pair<std::string,int>> &queries,
                       const std::vector<Protein> &nodes,std::vector<std::vector<NamedHit>> &rows,
                       uint64_t residues) {
    FILE *out=std::fopen(output,"wb");
    if(!out) throw std::runtime_error("Cannot open output");
    std::unordered_set<std::string> qnames;
    for(auto &[name,q]:queries) {
        if(!qnames.insert(name).second) continue;
        auto &hits=rows[q];
        trim(hits); std::sort(hits.begin(),hits.end(),better);
        std::unordered_set<std::string> names;
        for(const auto &h:hits) if(names.insert(h.id).second)
            std::fprintf(out,"%s\t%s\t%.4g\t%.4f\n",name.c_str(),h.id.c_str(),
                residues*double(nodes[q].seq.size())*std::exp2(-double(h.bits)),h.bits);
    }
    if(std::fclose(out)) throw std::runtime_error("Cannot finish output");
}
