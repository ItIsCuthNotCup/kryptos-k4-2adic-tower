#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <cassert>

using namespace std;

const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
int C4[97], P4[97];

void solve_q1_exact(int P) {
    cout << "=== EXACT ARBITRARY-26! QUAGMIRE I (Ac=AZ) AT PERIOD P=" << P << " ===\n";
    vector<int> by_p[26];
    for (int i=0;i<97;++i) if (P4[i]>=0) by_p[P4[i]].push_back(i);

    // Union-find with potentials mod 26 on key[0..P-1]
    int par[30], diff[30];
    for (int r=0;r<P;++r) { par[r]=r; diff[r]=0; }
    auto find = [&](int x) {
        int acc=0, r=x; while (par[r]!=r) { acc+=diff[r]; r=par[r]; } return make_pair(r, acc%26);
    };
    int eq_cnt = 0;
    for (int p=0;p<26;++p) {
        for (size_t k=1; k<by_p[p].size(); ++k) {
            int i = by_p[p][0], j = by_p[p][k];
            int rhs = (C4[j] - C4[i] + 26) % 26;
            auto [ri, di] = find(i % P);
            auto [rj, dj] = find(j % P);
            eq_cnt++;
            if (ri == rj) {
                if ((dj - di + 26) % 26 != rhs) {
                    cout << "  INCONSISTENT at " << (char)('A'+p) << " (" << i << "," << j << ")\n";
                    return;
                }
            } else {
                par[rj] = ri;
                diff[rj] = (rhs + di - dj + 52) % 26;
            }
        }
    }
    // Group residues by connected component AND identify which residues actually contain cribs!
    vector<int> roots;
    int root_of[30], off_of[30];
    bool has_crib[30] = {false};
    for (int i=0;i<97;++i) if (P4[i]>=0) has_crib[i%P] = true;
    for (int r=0;r<P;++r) {
        auto [rt, df] = find(r);
        root_of[r] = rt; off_of[r] = df;
        if (rt == r) roots.push_back(r);
    }
    vector<int> crib_roots, free_roots;
    for (int rt : roots) {
        bool hc = false;
        for (int r=0;r<P;++r) if (root_of[r]==rt && has_crib[r]) hc = true;
        if (hc) crib_roots.push_back(rt); else free_roots.push_back(rt);
    }
    cout << "  Total roots=" << roots.size() << " (crib-bearing roots=" << crib_roots.size()
         << ", uncovered roots=" << free_roots.size() << ")\n";
    for (int rt : crib_roots) {
        cout << "    Component root=" << rt << ": ";
        for (int r=0;r<P;++r) if (root_of[r]==rt) cout << "r" << r << "(+" << off_of[r] << ") ";
        cout << "\n";
    }
    // Fix crib_roots[0] = 0 (without loss of generality — global shift just shifts Ap!).
    // Enumerate ALL 26^(crib_roots.size()-1) assignments of remaining crib_roots!
    int n_free = (int)crib_roots.size() - 1;
    if (n_free > 5) { cout << "  Too many free crib components (" << n_free << ") to brute force directly.\n"; return; }
    long long total = 1;
    for (int k=0;k<n_free;++k) total *= 26;
    cout << "  Enumerating ALL " << total << " exact key-component assignments (checking 13/13 injectivity + covered IC)...\n";

    // Precompute covered positions (positions i where i%P belongs to a crib_root!)
    bool is_cov[30] = {false};
    for (int r=0;r<P;++r) for (int rt : crib_roots) if (root_of[r]==rt) is_cov[r] = true;
    vector<int> cov_pos;
    for (int i=0;i<97;++i) if (is_cov[i%P]) cov_pos.push_back(i);
    cout << "  Covered positions: " << cov_pos.size() << "/97\n";

    long long inj_cnt = 0; double max_ic = 0;
    int comp_val[30] = {0}, K[30];
    for (long long code = 0; code < total; ++code) {
        long long tmp = code;
        comp_val[crib_roots[0]] = 0;
        for (int k=0; k<n_free; ++k) { comp_val[crib_roots[k+1]] = tmp % 26; tmp /= 26; }
        for (int r=0; r<P; ++r) K[r] = (comp_val[root_of[r]] + off_of[r]) % 26;
        // Check injectivity of f(P) = (C_i - K[i%P]) % 26 on the 13 distinct crib letters!
        int fm[26]; fill(fm, fm+26, -1); int used[26] = {0}; bool ok = true;
        for (int i=0; i<97; ++i) if (P4[i]>=0) {
            int fv = (C4[i] - K[i%P] + 26) % 26;
            if (fm[P4[i]] == -1) { if (used[fv]) { ok=false; break; } fm[P4[i]]=fv; used[fv]=1; }
            else if (fm[P4[i]] != fv) { ok=false; break; }
        }
        if (!ok) continue;
        inj_cnt++;
        int cnt[26] = {0};
        for (int i : cov_pos) cnt[(C4[i] - K[i%P] + 26) % 26]++;
        int s = 0; for (int c=0;c<26;++c) s += cnt[c]*(cnt[c]-1);
        double ic = (double)s / (cov_pos.size() * (cov_pos.size() - 1));
        if (ic > max_ic) { max_ic = ic; }
        if (ic >= 0.062) {
            cout << "    [HIGH IC Q1 P=" << P << "] code=" << code << " IC=" << fixed << setprecision(5) << ic << " K=";
            for (int r=0;r<P;++r) cout << (is_cov[r] ? (char)('A'+K[r]) : '?');
            cout << "\n";
        }
    }
    cout << "  Result P=" << P << ": injective=" << inj_cnt << "/" << total
         << ", max covered IC=" << fixed << setprecision(5) << max_ic << "\n\n";
}

int main() {
    for (int i=0;i<97;++i) { C4[i]=K4[i]-'A'; P4[i]=-1; }
    string c1="EASTNORTHEAST", c2="BERLINCLOCK";
    for (int k=0;k<(int)c1.size();++k) P4[21+k]=c1[k]-'A';
    for (int k=0;k<(int)c2.size();++k) P4[63+k]=c2[k]-'A';

    solve_q1_exact(13);
    solve_q1_exact(16);
    solve_q1_exact(18);
    solve_q1_exact(19);
    solve_q1_exact(20);
    return 0;
}
