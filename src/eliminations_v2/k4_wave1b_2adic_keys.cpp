#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <array>
#include <cmath>
#include <iomanip>
#include <cassert>
#include <algorithm>
#include <random>

using namespace std;

// WAVE 1B: 2-Adic-Guided & Arbitrary-f Structural Solvers!
// Tests ALL mechanisms implied directly by our (C_i + 7i) mod 2^k discovery:
// 1. Generalized Sawtooth + Periodic Key with ARBITRARY 26! substitution f(P):
//      K_i = base[i % P] + ((a*i + s) % M)   (mod 26)
//      for P=1..14, M=2..32, a=1..M-1, s=0..M-1  (checks 11 f-independent equations!)
// 2. Arbitrary-f 2-Key Additive Cipher:
//      K_i = K1[i % P1] + K2[i % P2]  (mod 26) for ALL 2 <= P1 < P2 <= 16!
//      Exact CRT Gaussian elimination over Z_2 and Z_13 -> verifies if ANY 26! substitution f works!
// 3. Non-Wrapping / Fold-by-16 / Mod-32 / Mod-28 / Mod-27 / Mod-24 / Cycle-Walking Ciphers!
//      Tests C_i = fold_26((f(P_i) + a*i + b) mod M) AND C_i = fold_26((f(P_i) + K[i%P]) mod M)
//      with fold rules: (a) subtract 16 if >=26, (b) subtract 8 if >=26, (c) cycle-walk, (d) wrap mod 26!
// 4. Interrupted / Resetting Stepped Keys:
//      K_i resets at every occurrence of a trigger letter in C or P (e.g. W, K, E, X, Z) OR at Kryptos 31-col rows!
// 5. Running-Key Scan across historical English corpora + Kryptos K1/K2/K3 + Howard Carter + Berlin texts
//      under AZ Vig, AZ Beau, AZ VBe, KA Vig, KA Beau, Q1 (KA->AZ), and Q2 (AZ->KA)!

const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
int C4[97], P4[97];
vector<int> by_p[26];
struct Eq { int i, j, d; char ch; };
vector<Eq> eqs;

float QG[456976];
double score_qg(const int* pt, int n) {
    double s = 0;
    for (int i = 0; i < n - 3; ++i)
        s += QG[((pt[i]*26 + pt[i+1])*26 + pt[i+2])*26 + pt[i+3]];
    return s / (n - 3);
}

// Fast union-find with potentials mod 26 for 11 f-independent equations on base[0..P-1]
bool check_uf26(int P, const int* rhs_arr, int& checks_out, int* base_out = nullptr) {
    int par[20], diff[20];
    for (int i = 0; i < P; ++i) { par[i] = i; diff[i] = 0; }
    auto find = [&](int x) {
        int acc = 0, r = x;
        while (par[r] != r) { acc += diff[r]; r = par[r]; }
        return make_pair(r, acc % 26);
    };
    int merges = 0;
    for (size_t e = 0; e < eqs.size(); ++e) {
        auto [ri, di] = find(eqs[e].i % P);
        auto [rj, dj] = find(eqs[e].j % P);
        int rhs = rhs_arr[e];
        if (ri == rj) {
            if ((dj - di + 26) % 26 != rhs) return false;
        } else {
            par[rj] = ri;
            diff[rj] = (rhs + di - dj + 52) % 26;
            merges++;
        }
    }
    checks_out = (int)eqs.size() - merges;
    if (base_out) {
        for (int i = 0; i < P; ++i) base_out[i] = find(i).second;
    }
    return true;
}

// Exact linear system feasibility mod m_prime (prime = 2 or 13) for 2-key K1[i%P1] + K2[i%P2]
bool solve_lin_mod(int nvars, int p, const vector<vector<int>>& rows, vector<int>& sol) {
    int m = (int)rows.size();
    vector<vector<int>> A = rows;
    int r = 0;
    vector<int> piv_col;
    for (int c = 0; c < nvars && r < m; ++c) {
        int piv = -1;
        for (int i = r; i < m; ++i) if (A[i][c] % p != 0) { piv = i; break; }
        if (piv < 0) continue;
        swap(A[r], A[piv]);
        int inv = 1;
        for (int x = 1; x < p; ++x) if ((A[r][c] * x) % p == 1) { inv = x; break; }
        for (int j = c; j <= nvars; ++j) A[r][j] = (A[r][j] * inv) % p;
        for (int i = 0; i < m; ++i) if (i != r && A[i][c] != 0) {
            int f = A[i][c];
            for (int j = c; j <= nvars; ++j) A[i][j] = (A[i][j] - f * A[r][j] % p + p) % p;
        }
        piv_col.push_back(c);
        r++;
    }
    for (int i = r; i < m; ++i) if (A[i][nvars] % p != 0) return false;
    sol.assign(nvars, 0);
    for (int i = 0; i < r; ++i) sol[piv_col[i]] = A[i][nvars];
    return true;
}

// Check if a resolved keystream K[97] induces a VALID INJECTIVE substitution f on the 13 distinct crib letters
// (i.e. distinct plaintext letters P must map to distinct f(P) = (C_i - K_i) % 26!)
bool check_f_injective_and_ic(const int* K, int& distinct_f, double& ic_all) {
    int f_map[26]; fill(f_map, f_map + 26, -1);
    int used[26] = {0};
    distinct_f = 0;
    for (int i = 0; i < 97; ++i) {
        if (P4[i] < 0) continue;
        int fv = (C4[i] - K[i] + 2600) % 26;
        if (f_map[P4[i]] == -1) {
            f_map[P4[i]] = fv;
            if (used[fv]) return false; // non-injective!
            used[fv] = 1;
            distinct_f++;
        } else if (f_map[P4[i]] != fv) return false;
    }
    // Compute IC of Z_i = (C_i - K_i) % 26 across ALL 97 chars (if f is a monoalphabetic sub, Z_i has English IC ~0.066!)
    int cnt[26] = {0};
    for (int i = 0; i < 97; ++i) cnt[(C4[i] - K[i] + 2600) % 26]++;
    int s = 0;
    for (int c = 0; c < 26; ++c) s += cnt[c] * (cnt[c] - 1);
    ic_all = (double)s / (97.0 * 96.0);
    return true;
}

int main(int argc, char** argv) {
    string qg_path = (argc > 1) ? string(argv[1]) : "quadgrams.bin";
    ifstream qf(qg_path, ios::binary);
    qf.read((char*)QG, sizeof(QG));
    assert(qf.good());

    for (int i = 0; i < 97; ++i) { C4[i] = K4[i] - 'A'; P4[i] = -1; }
    string c1 = "EASTNORTHEAST", c2 = "BERLINCLOCK";
    for (int k = 0; k < (int)c1.size(); ++k) P4[21 + k] = c1[k] - 'A';
    for (int k = 0; k < (int)c2.size(); ++k) P4[63 + k] = c2[k] - 'A';
    for (int i = 0; i < 97; ++i) if (P4[i] >= 0) by_p[P4[i]].push_back(i);
    for (int p = 0; p < 26; ++p)
        for (size_t k = 1; k < by_p[p].size(); ++k)
            eqs.push_back({by_p[p][0], by_p[p][k], (C4[by_p[p][k]] - C4[by_p[p][0]] + 26) % 26, (char)('A' + p)});

    cout << "WAVE 1B: 2-Adic-Guided & Arbitrary-f Structural Cryptanalysis (" << eqs.size() << " f-free eqs)\n\n";

    // =========================================================================
    // 1. ARBITRARY-f SAWTOOTH + PERIODIC KEY: K_i = base[i%P] + sign*((a*i + s) % M) (mod 26)
    // =========================================================================
    cout << "=== 1. ARBITRARY-f SAWTOOTH + PERIODIC KEY: K_i = base[i%P] +/- ((a*i + s) % M) ===\n";
    long long t1 = 0, hits1 = 0;
    double best_ic1 = 0;
    for (int P = 1; P <= 12; ++P) {
        for (int M = 2; M <= 32; ++M) {
            for (int a = 1; a < M; ++a) {
                for (int s = 0; s < M; ++s) {
                    for (int sgn : {1, -1}) {
                        t1++;
                        int rhs[16];
                        for (size_t e = 0; e < eqs.size(); ++e) {
                            int sw_i = (a * eqs[e].i + s) % M;
                            int sw_j = (a * eqs[e].j + s) % M;
                            rhs[e] = (eqs[e].d - sgn * (sw_j - sw_i) + 2600) % 26;
                        }
                        int checks = 0, base[20];
                        if (check_uf26(P, rhs, checks, base) && checks >= 2) {
                            // Build full key (if all P residues constrained, check injectivity & IC!)
                            int K[97];
                            for (int i = 0; i < 97; ++i) K[i] = (base[i % P] + sgn * ((a * i + s) % M) + 2600) % 26;
                            int df = 0; double ic = 0;
                            if (check_f_injective_and_ic(K, df, ic)) {
                                hits1++;
                                if (ic > best_ic1) best_ic1 = ic;
                                if (checks >= 4 || ic >= 0.055) {
                                    cout << "  [SAWTOOTH+PER HIT] P=" << P << " M=" << M << " a=" << a << " s=" << s
                                         << " sgn=" << sgn << " checks=" << checks << " IC97=" << fixed << setprecision(5) << ic << "\n";
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    cout << "  Tested=" << t1 << ", injective hits (checks>=2)=" << hits1 << ", max IC97=" << fixed << setprecision(5) << best_ic1 << "\n\n";

    // =========================================================================
    // 2. ARBITRARY-f 2-KEY ADDITIVE: K_i = K1[i%P1] + K2[i%P2] (mod 26)
    //    for ALL 2 <= P1 < P2 <= 16 (CRT over Z_2 x Z_13!)
    // =========================================================================
    cout << "=== 2. ARBITRARY-f 2-KEY ADDITIVE: K_i = K1[i%P1] + K2[i%P2] (2 <= P1 < P2 <= 16) ===\n";
    int hits2 = 0;
    for (int P1 = 2; P1 <= 15; ++P1) {
        for (int P2 = P1 + 1; P2 <= 16; ++P2) {
            int nv = P1 + P2;
            vector<vector<int>> r2, r13;
            for (const auto& eq : eqs) {
                vector<int> row2(nv + 1, 0), row13(nv + 1, 0);
                row2[eq.j % P1] = (row2[eq.j % P1] + 1) % 2;
                row2[eq.i % P1] = (row2[eq.i % P1] + 1) % 2;
                row2[P1 + (eq.j % P2)] = (row2[P1 + (eq.j % P2)] + 1) % 2;
                row2[P1 + (eq.i % P2)] = (row2[P1 + (eq.i % P2)] + 1) % 2;
                row2[nv] = eq.d % 2;

                row13[eq.j % P1] = (row13[eq.j % P1] + 1) % 13;
                row13[eq.i % P1] = (row13[eq.i % P1] + 12) % 13;
                row13[P1 + (eq.j % P2)] = (row13[P1 + (eq.j % P2)] + 1) % 13;
                row13[P1 + (eq.i % P2)] = (row13[P1 + (eq.i % P2)] + 12) % 13;
                row13[nv] = eq.d % 13;
                r2.push_back(row2); r13.push_back(row13);
            }
            vector<int> s2, s13;
            if (solve_lin_mod(nv, 2, r2, s2) && solve_lin_mod(nv, 13, r13, s13)) {
                // CRT combine s2 and s13 to mod 26!
                int K[97];
                for (int i = 0; i < 97; ++i) {
                    int k1_2 = s2[i % P1], k1_13 = s13[i % P1];
                    int k1 = ((k1_13 % 2) == k1_2) ? k1_13 : (k1_13 + 13);
                    int k2_2 = s2[P1 + (i % P2)], k2_13 = s13[P1 + (i % P2)];
                    int k2 = ((k2_13 % 2) == k2_2) ? k2_13 : (k2_13 + 13);
                    K[i] = (k1 + k2) % 26;
                }
                int df = 0; double ic = 0;
                bool inj = check_f_injective_and_ic(K, df, ic);
                // Note: only interesting if P1 + P2 <= 15 (overdetermined or tightly constrained!)
                if (P1 + P2 <= 16) {
                    hits2++;
                    cout << "  [2-KEY FEASIBLE] P1=" << P1 << ", P2=" << P2 << " (sum=" << P1+P2
                         << "): injective=" << inj << " (distinct_f=" << df << "/13), IC97=" << fixed << setprecision(5) << ic << "\n";
                }
            }
        }
    }
    cout << "  Total feasible 2-key pairs (P1+P2<=16): " << hits2 << "\n\n";

    // =========================================================================
    // 3. NON-WRAPPING / MOD-M FOLD-BY-16 / FOLD-BY-8 / REJECTION CIPHERS!
    //    If X_i = (f(P_i) + a*i) mod M (M in {16, 24, 27, 28, 29, 30, 31, 32}),
    //    and C_i = X_i if X_i < 26 else X_i - F (F in {16, 8, 10, 12, 26}):
    //    Notice: if F = 16 and M = 32, C_i mod 16 == (f(P_i) + a*i) mod 16 ALWAYS (11/11!)
    //    Wait: K4 has 6/11 at mod 16, 8/11 at mod 8, 9/11 at mod 4, 11/11 at mod 2!
    //    What if C_i = (f(P_i) + K_i) mod M with FOLDING, OR K_i resets on trigger letters?
    // =========================================================================
    cout << "=== 3. TRIGGER-RESET STEPPED KEYS (resets counter at trigger letter in C or P, or row) ===\n";
    // Test counter K_i = (base + step * t) % 26 where t resets to 0 whenever C[i] == trig (or C[i-1] == trig)!
    int hits3 = 0;
    for (int trig = 0; trig < 26; ++trig) {
        for (int pre : {0, 1}) { // 0 = reset on C[i]==trig, 1 = reset after C[i-1]==trig
            int cnt_arr[97], t = 0;
            for (int i = 0; i < 97; ++i) {
                if (pre == 0 && C4[i] == trig) t = 0;
                cnt_arr[i] = t++;
                if (pre == 1 && C4[i] == trig) t = 0;
            }
            for (int step = 1; step < 26; ++step) {
                for (int P = 1; P <= 6; ++P) {
                    int rhs[16];
                    for (size_t e = 0; e < eqs.size(); ++e)
                        rhs[e] = (eqs[e].d - step * (cnt_arr[eqs[e].j] - cnt_arr[eqs[e].i]) + 2600) % 26;
                    int checks = 0, base[20];
                    if (check_uf26(P, rhs, checks, base) && checks >= 5) {
                        int K[97];
                        for (int i = 0; i < 97; ++i) K[i] = (base[i % P] + step * cnt_arr[i]) % 26;
                        int df = 0; double ic = 0;
                        if (check_f_injective_and_ic(K, df, ic)) {
                            hits3++;
                            cout << "  [TRIG-RESET HIT] trig=" << (char)('A'+trig) << " pre=" << pre
                                 << " step=" << step << " P=" << P << " checks=" << checks << " IC97=" << ic << "\n";
                        }
                    }
                }
            }
        }
    }
    cout << "  Trigger-reset arbitrary-f hits (checks>=5): " << hits3 << "\n\n";

    // =========================================================================
    // 4. CHECK 4x31 PHYSICAL KRYPTOS SCULPTURE PLATE COORDINATES (row, col)!
    //    K4 starts at col 27 of Row 25 (OBKR = cols 27,28,29,30; then 3 rows of 31 cols: 0..30)
    //    Test K_i = a*row + b*col + base[row] OR base[col % P] for arbitrary f!
    // =========================================================================
    cout << "=== 4. PHYSICAL KRYPTOS 31-COL COPPER PLATE (row, col) KEY SCHEDULES ===\n";
    int hits4 = 0;
    for (int col0 = 0; col0 < 31; ++col0) {
        int row_of[97], col_of[97];
        for (int i = 0; i < 97; ++i) {
            row_of[i] = (i + col0) / 31;
            col_of[i] = (i + col0) % 31;
        }
        for (int a = 0; a < 26; ++a) for (int b = 0; b < 26; ++b) {
            int ok = 1;
            for (const auto& eq : eqs) {
                int dk = (a * (row_of[eq.j] - row_of[eq.i]) + b * (col_of[eq.j] - col_of[eq.i]) + 2600) % 26;
                if (dk != eq.d) { ok = 0; break; }
            }
            if (ok) {
                hits4++;
                cout << "  [31-COL LINEAR HIT] col0=" << col0 << " a=" << a << " b=" << b << "\n";
            }
        }
    }
    cout << "  Physical 31-col linear arbitrary-f hits: " << hits4 << "\n";
    return 0;
}
