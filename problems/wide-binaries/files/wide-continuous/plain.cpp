// Optional independent quadratic-time check, no pruning or predecessor tree.
// Compare the k=9 rows from --single with two exhaustive forward passes.
// c++ -O3 -std=c++17 plain.cpp -o plain && ./plain ORDER SINGLE
// dainuofei. CC BY 4.0.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

using I = std::int64_t;
constexpr I scale=1000000000;
constexpr int k=9;
using Word=std::vector<char>;

std::vector<I> solve(const Word &word) {
    int n=int(word.size());
    std::vector<int> f(n+1), q(n+1), s(n+1);
    std::vector<I> score(n+1,-1);
    score[0]=0;
    for (int j=1; j<=n; ++j) {
        char c=word[j-1];
        f[j]=f[j-1]+(c=='F');
        q[j]=q[j-1]+(c!='S');
        s[j]=s[j-1]+(c=='S');
        I best=-1;
        // Directly use q*s/f, including the shift counts.
        // Every path is <= scale * 440634 * 6535 < 2^63.
        for (int i=0; i<j; ++i) {
            int retained=f[j]-f[i];
            if (retained<k) break;
            if (score[i]<0) continue;
            I bonus=scale*(s[j]-s[i])*(q[j]-q[i])/retained;
            best=std::max(best,score[i]+bonus);
        }
        score[j]=best;
    }
    return score;
}

int main(int argc, char **argv) {
    if (argc!=3) return 1;
    std::ifstream file(argv[1]),single(argv[2]);
    Word w;
    std::string line;
    while (std::getline(file,line)) {
        for (size_t i=0; i<line.size(); ++i) {
            if (i%2) {
                if (line[i]!=',') return 1;  // these particular data have no ties
            } else w.push_back(line[i]);
        }
    }
    if (w.size()!=447169 || std::count(w.begin(),w.end(),'F')!=285715 ||
        std::count(w.begin(),w.end(),'S')!=6535 || std::count(w.begin(),w.end(),'U')!=154919)
        return 1;
    int n=int(w.size()), m, j, tests=0;
    I val;
    std::vector<I> expected(n+1,-1);
    while (single>>m>>j>>val) if (m==k) {
        if (j<=0 || j>=n || val<0 || expected[j]!=-1) return 1;
        expected[j]=val+scale*6535;
    }
    auto left=solve(w);
    std::cout<<"Left pass done"<<std::endl;
    std::reverse(w.begin(),w.end());
    auto right=solve(w);
    for (int i=1; i<n; ++i) {
        if (left[i]<0 || right[n-i]<0) {
            if (expected[i]>=0) return 1;
        } else {
            if (expected[i]!=left[i]+right[n-i]) return 1;
            ++tests;
        }
    }
    std::cout<<tests<<" feasible cuts checked (including all ties in scores)\n";
    return tests>0 && left[n]==right[n]?0:1;
}
