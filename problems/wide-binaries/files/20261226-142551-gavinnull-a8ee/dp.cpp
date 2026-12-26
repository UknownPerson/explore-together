// Max over refinements of the old 10 bins (old edges kept, any extra cuts between atoms,
// every new bin has >= k F-rows) of sum_b U_b*S_b/F_b.  Exact O(n^2) DP per old bin.
// usage: dp atoms.txt k [cutsfile]
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cmath>
using namespace std;
int main(int argc, char** argv) {
    FILE* f = fopen(argv[1], "r");
    long k = atol(argv[2]);
    vector<int> B; vector<long> F, U, S; vector<double> V;
    int b; long fi, ui, si; double v;
    while (fscanf(f, "%d %ld %ld %ld %lf", &b, &fi, &ui, &si, &v) == 5) {
        B.push_back(b); F.push_back(fi); U.push_back(ui); S.push_back(si); V.push_back(v);
    }
    fclose(f);
    size_t N = B.size();
    double total = 0; long Stot = 0;
    vector<double> cuts;  // s-values (midpoints) of extra cuts in the optimum
    size_t start = 0;
    while (start < N) {
        size_t end = start;
        while (end < N && B[end] == B[start]) end++;
        size_t n = end - start;
        vector<long> PF(n + 1, 0), PU(n + 1, 0), PS(n + 1, 0);
        for (size_t j = 0; j < n; j++) {
            PF[j + 1] = PF[j] + F[start + j]; PU[j + 1] = PU[j] + U[start + j]; PS[j + 1] = PS[j] + S[start + j];
        }
        Stot += PS[n];
        vector<double> best(n + 1, -1.0);  // -1 = infeasible (values are >= 0)
        vector<long> arg(n + 1, -1);
        best[0] = 0;
        size_t imax = 0;  // largest i with PF[j]-PF[i] >= k, monotone in j
        bool any = false;
        for (size_t j = 1; j <= n; j++) {
            while (imax + 1 <= j && PF[j] - PF[imax + 1] >= k) imax++;
            if (PF[j] - PF[0] < k) continue;
            double bj = -1; long aj = -1;
            for (size_t i = 0; i <= imax; i++) {
                if (best[i] < 0) continue;
                double c = best[i] + (double)(PU[j] - PU[i]) * (double)(PS[j] - PS[i]) / (double)(PF[j] - PF[i]);
                if (c > bj) { bj = c; aj = (long)i; }
            }
            best[j] = bj; arg[j] = aj;
        }
        if (best[n] < 0) { printf("bin %d infeasible for k=%ld\n", B[start], k); return 1; }
        total += best[n];
        for (long j = (long)n; j > 0; j = arg[j]) {
            long i = arg[j];
            if (i > 0) cuts.push_back(0.5 * (V[start + i - 1] + V[start + i]));
        }
        printf("bin %d atoms %zu F %ld U %ld S %ld best %.9f\n", B[start], n, PF[n], PU[n], PS[n], best[n]);
        start = end;
    }
    printf("k=%ld extra=%.9f equiv=%.9f S=%ld\n", k, total, total + Stot, Stot);
    if (argc > 3) {
        FILE* o = fopen(argv[3], "w");
        for (double c : cuts) fprintf(o, "%.17g\n", c);
        fclose(o);
    }
    return 0;
}
