#pragma once
#include "network.hpp"

// Form small, high-confidence groups. A link between groups has to be
// reproduced by multiple different member pairs before it can raise a
// previously weak query-target score.
struct GroupEvidence {
    std::vector<int> group;
    std::vector<std::vector<int>> members;
    Graph links;
    struct Pair {int a,b,left,right;float bits;};
    GroupEvidence(const Graph &original,const Graph &training,float join,int limit=32) {
        int n=original.size();
        std::vector<int> parent(n),size(n,1);std::iota(parent.begin(),parent.end(),0);
        auto root=[&](int x){while(parent[x]!=x) {parent[x]=parent[parent[x]];x=parent[x];} return x;};
        std::vector<Pair> pairs;
        for(int i=0;i<n;++i) for(auto e:training[i]) {
            if(e.score<join) break;
            if(e.id>i) pairs.push_back({0,0,i,e.id,e.score});
        }
        auto order=[](const Pair &a,const Pair &b){
            if(a.a!=b.a) return a.a<b.a;
            if(a.b!=b.b) return a.b<b.b;
            if(a.bits!=b.bits) return a.bits>b.bits;
            if(a.left!=b.left) return a.left<b.left;
            return a.right<b.right;
        };
        std::sort(pairs.begin(),pairs.end(),order);
        for(auto &p:pairs) {
            int a=root(p.left),b=root(p.right);
            if(a!=b && size[a]+size[b]<=limit) {parent[b]=a;size[a]+=size[b];}
        }
        group.resize(n);std::vector<int> compact(n,-1);
        for(int i=0;i<n;++i) {
            int r=root(i);
            if(compact[r]<0){compact[r]=members.size();members.emplace_back();}
            group[i]=compact[r];members[group[i]].push_back(i);
        }
        pairs.clear();links.resize(members.size());
        for(int i=0;i<n;++i) for(auto e:original[i]) {
            if(e.score<22.5f) break;
            if(e.id<=i || group[i]==group[e.id]) continue;
            int a=i,b=e.id;
            if(group[a]>group[b]) std::swap(a,b);
            if(members[group[a]].size()==1 && members[group[b]].size()==1) continue;
            pairs.push_back({group[a],group[b],a,b,e.score});
        }
        std::sort(pairs.begin(),pairs.end(),order);
        for(size_t i=0;i<pairs.size();) {
            size_t j=i;
            int a=pairs[i].a,b=pairs[i].b;
            std::array<int,8> left{},right{};int k=0;float best=0;
            int n1=members[a].size(),n2=members[b].size();
            float pen=.45f*std::log2(n1*n2);
            while(j<pairs.size() && pairs[j].a==a && pairs[j].b==b) {
                auto &p=pairs[j++];
                if(k==8 || (n1>1 && std::find(left.begin(),left.begin()+k,p.left)!=left.begin()+k) ||
                           (n2>1 && std::find(right.begin(),right.begin()+k,p.right)!=right.begin()+k)) continue;
                left[k]=p.left;right[k]=p.right;++k;
                if(k>=2) best=std::max(best,p.bits+(n1>1 && n2>1 ? 3.1f : 2.3f)*std::log2(float(k))-pen);
            }
            if(best>=23.f) {links[a].push_back({b,best});links[b].push_back({a,best});}
            i=j;
        }
    }
    void accumulate(int q,std::vector<float> &evidence) const {
        for(auto e:links[group[q]]) for(int t:members[e.id]) evidence[t]=std::max(evidence[t],e.score);
    }
};
