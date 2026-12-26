// Maximum reweighted count over ALL subdivisions. dainuofei, CC BY 4.0.
// c++ -O3 -std=c++17 refine.cpp -o refine
// ./refine ORDER K [K ...]  OR  ./refine ORDER --single K [K ...]  OR  ./refine --test
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Int = std::int64_t;
constexpr Int SCALE = 1000000000LL;
void check(bool ok, const std::string &why) {
    if (!ok) throw std::runtime_error(why);
}

struct Counts {
    int f = 0, u = 0, s = 0;
};

using Prefix = std::vector<Counts>;
Prefix parse(const std::string &line) {
    check(line.size() <= 2000000, "line length");
    Prefix a(1);
    std::istringstream input(line);
    std::string group;
    while (std::getline(input, group, ',')) {
        check(!group.empty(), "empty event");
        Counts x = a.back();
        for (char c : group) {
            if (c == 'F') ++x.f;
            else if (c == 'U') ++x.u;
            else if (c == 'S') ++x.s;
            else throw std::runtime_error("unknown event");
        }
        a.push_back(x);
    }
    Counts x = a.back();
    // Disjoint intervals imply sum u_i*s_i <= u_total*s_total.
    check(x.f > 0 && 2 * SCALE * x.u <= std::numeric_limits<Int>::max() / std::max(x.s,1), "range");
    return a;
}

struct Best {
    Int score = -1;
    int arg = -1;
};
Best better(Best a, Best b) {
    // Prefer the rightmost arg on equal scores.
    return (b.score > a.score || (b.score == a.score && b.arg > a.arg)) ? b : a;
}

class Refine {
    const Prefix &a;
    int k, n, width = 1;
    std::vector<Best> tree;
    std::vector<int> pred;
    void insert(int i, Int val) {
        int p = i + width;
        tree[p] = {val, i};
        while ((p /= 2) > 0) tree[p] = better(tree[2*p], tree[2*p+1]);
    }
    // For i in [l,r], this upper-bounds floor(SCALE * (u_j-u_i)(s_j-s_i)/(f_j-f_i)).
    // It is exact when l=r. Only call on nodes with r before the legal cutoff.
    Int bonus(int l, int r, int j) const {
        return SCALE * (a[j].u-a[l].u) * (a[j].s-a[l].s) / (a[j].f-a[r].f);
    }
    void search(int p, int l, int r, int last, int j, Best &best) const {
        if (l > last || tree[p].score < 0) return;
        if (r <= last) {
            if (a[j].s == a[l].s || a[j].u == a[l].u) {
                best = better(best, tree[p]);
                return;
            }
            Int hi = tree[p].score + bonus(l, r, j);
            if (hi < best.score || (hi == best.score && r <= best.arg)) return;
            int i = tree[p].arg;
            best = better(best, {tree[p].score + bonus(i,i,j), i});
            if (l == r) return;
        }
        int mid = (l+r)/2;
        search(p*2+1, mid+1, r, last, j, best);
        search(p*2, l, mid, last, j, best);
    }
public:
    Refine(const Prefix &data, int minimum): a(data), k(minimum), n(int(a.size())-1) {
        check(k > 0 && k <= a.back().f, "infeasible minimum");
        while (width <= n) width *= 2;
        tree.resize(2*width);
        pred.resize(n+1, -1);
        insert(0,0);
    }
    Best solve(bool slow_check = false) {
        int last = -1;
        Best best;
        for (int j = 1; j <= n; ++j) {
            while (last+1 < j && a[last+1].f <= a[j].f-k) ++last;
            if (last < 0) continue;
            best = Best{};
            search(1,0,width-1,last,j,best);
            check(best.arg >= 0 && a[best.arg].f <= a[j].f-k, "missing predecessor");
            if (slow_check) {
                Best slow;
                for (int i = 0; i < j; ++i) {
                    if (a[j].f-a[i].f < k || tree[i+width].score < 0) continue;
                    Int val = tree[i+width].score + bonus(i,i,j);
                    slow = better(slow,{val,i});
                }
                check(slow.score == best.score && slow.arg == best.arg, "unpruned check");
            }
            pred[j] = best.arg;
            insert(j,best.score);
        }
        return best;
    }
    Int at(int j) const {return tree[width+j].score;}
    std::vector<int> path() const {
        std::vector<int> result;
        for (int j=n; j>0; j=pred[j]) {
            check(0 <= pred[j] && pred[j] < j, "invalid path");
            result.push_back(j);
        }
        std::reverse(result.begin(), result.end());
        return result;
    }
};

void tests() {
    std::mt19937 gen(260714);
    int cases=0;
    for (int t=0; t<300; ++t) {
        std::string line="F";
        int n=5+int(gen()%120);
        for (int i=0; i<n; ++i) {
            if (gen()%4) line+=",";
            line+="FFUUS"[gen()%5];
        }
        Prefix a=parse(line);
        for (int k=1; k<=a.back().f; ++k) {
            Refine(a,k).solve(true);
            ++cases;
        }
    }
    std::cout<<"Unpruned score and path checks: "<<cases<<"\n";
}

int main(int argc, char **argv) {
    try {
        if (argc==2 && std::string(argv[1])=="--test") { tests(); return 0; }
        check(argc>=3,"usage: refine ORDER [--single] K [K ...]");
        bool single = std::string(argv[2]) == "--single";
        check(!single || argc>=4, "no minimum");
        std::ifstream in(argv[1]);
        check(bool(in), "order file");
        std::vector<std::string> lines;
        std::vector<Prefix> data;
        std::string line;
        while (std::getline(in,line)) {
            lines.push_back(line);
            data.push_back(parse(line));
        }
        check(!data.empty(),"no groups");
        for (int h=single?3:2; h<argc; ++h) {
            int k=std::stoi(argv[h]);
            // Keep one arbitrary cut. A forward and a reverse pass give
            // each possible constrained optimum as a sum of two lookups.
            if (single) {
                std::string pool;
                for (const auto &x: lines) pool += (pool.empty() ? "" : ",") + x;
                const auto a=parse(pool);
                std::reverse(pool.begin(),pool.end());
                const auto b=parse(pool);
                Refine left(a,k), right(b,k);
                check(left.solve().score == right.solve().score, "reversed objective");
                int n=int(a.size())-1;
                for (int i=1; i<n; ++i) {
                    Int x=left.at(i), y=right.at(n-i);
                    if (x>=0 && y>=0) std::cout<<k<<" "<<i<<" "<<x+y<<"\n";
                }
                std::cout.flush();
                continue;
            }
            for (size_t b=0; b<data.size(); ++b) {
                Refine run(data[b],k);
                auto opt=run.solve();
                std::cout<<k<<" "<<b<<" "<<opt.score;
                for (int j: run.path()) std::cout<<" "<<j;
                std::cout<<"\n";
            }
            std::cout.flush();
        }
        return 0;
    } catch (const std::exception &e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
