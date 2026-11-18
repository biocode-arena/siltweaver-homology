#pragma once
#include "core.hpp"

static const Byte reduced[32]={0,1,2,3,4,2,3,5,6,7,7,1,8,9,10,11,11,12,9,7,15,
                               15,15,15,15,15,15,15,15,15,15,15};
struct Pattern {
    std::array<int,6> p{};
    int weight=0, span=0;
    explicit Pattern(std::initializer_list<int> positions) {
        std::copy(positions.begin(),positions.end(),p.begin());
        weight=positions.size();
        span=p[weight-1]+1;
    }
};
