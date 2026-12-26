// Ranges constructed by corridor.py. Exhaustive prefix recurrence, no pruning.
// c++ -std=c++17 -O3 corridor.cpp -o corridor && ./corridor < states.txt
// dainuofei, CC BY 4.0.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Int=std::int64_t;
constexpr Int unit=1000000000;
struct Cut { int f,u,s,stable; };
using List=std::vector<Cut>;

Int solve(const List &v,int k) {
    std::vector<Int> best(v.size(),-1);
    best[0]=0;
    for (std::size_t j=1; j<v.size(); ++j) {
        Int score=-1;
        for (std::size_t i=0; i<j; ++i) {
            int f=v[j].f-v[i].f;
            if (f<k) break;
            int s=v[j].s-v[i].s;
            if (s<0 || best[i]<0) continue;
            Int term=(unit*(v[j].u-v[i].u)*s)/f;
            score=std::max(score,best[i]+term);
        }
        best[j]=score;
    }
    if (best.back()<0) throw std::runtime_error("no feasible path");
    return best.back();
}

int main() {
    Int lower=6535*unit,upper=6535*unit+6535;
    int nf=0,nu=0,ns=0;
    for (int box=0; box<10; ++box) {
        Cut x;
        List all,stable;
        while (std::cin>>x.f>>x.u>>x.s>>x.stable && x.f>=0) {
            if (x.f>285715 || x.u<0 || x.u>154919 || x.s<0 || x.s>6535) return 1;
            if (!all.empty() && (all.back().f>x.f || all.back().u>x.u)) return 1;
            all.push_back(x);
            if (x.stable) stable.push_back(x);
        }
        if (!std::cin || all.empty() || !all.front().stable || !all.back().stable) return 1;
        if (all.front().f || all.front().u || all.front().s) return 1;
        nf+=all.back().f; nu+=all.back().u; ns+=all.back().s;
        lower+=solve(stable,8);
        upper+=solve(all,9);
    }
    if (nf!=285715 || nu!=154919 || ns!=6535) return 1;
    std::cout<<"k=8 guaranteed maximum at least "<<lower<<" ticks\n"
             <<"k=9 guaranteed maximum below "<<upper<<" ticks\n";
    return lower>8305*unit && upper<8305*unit?0:1;
}
