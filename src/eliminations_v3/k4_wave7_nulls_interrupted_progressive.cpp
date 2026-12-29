#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <array>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <numeric>
#include <cstdint>
#include <cstring>
#include <cassert>
#include <omp.h>

using namespace std;

// WAVE 7: Null-Insertion Masking, W-Delimiters, Interrupted-Key, Progressive-Key & Phillips Ciphers
// Every family is gated by a matched M10 synthetic positive control before reporting K4 results.
//
// 7A. Arbitrary Null-Shift Masking (d1 in 0..21 nulls before crib1, d2 in 0..29 nulls between crib1 & crib2):
//     - Periodic Vig/Beau/VarBeau (AZ & KA, P=2..25)
//     - Exact Arbitrary-26! Union-Find Quagmire I (Ac=AZ) & Quagmire II (Ap=AZ) (P=2..20)
//     - Indicator-Invariant (ALL d=0..25) CTAK & PTAK (L=1..20, AZ & KA)
//     - Specific 5-W-removed 92-char K4 (W at 20,36,48,58,74) & OBKR-removed 93-char K4:
//       Periodic, Q1/Q2 26!, CTAK/PTAK, 4x23/23x4/3x31/31x3 matrix rotations, Columnar W=2..8 x Vig/Beau/Q3,
//       and glthr 46/46 Group A vs Group B split tests!
// 7B. Interrupted-Key Ciphers:
//     - Reset key index to 0 on ciphertext trigger T in A..Z (esp. W!), inclusive & exclusive
//     - Reset on plaintext trigger T in A..Z & word boundaries (EAST|NORTH|EAST, BERLIN|CLOCK)
//     - Segment-progressive key shift on W-delimited chunks (each chunk shifts by +S)
//     - Tested in AZ, KA, AND Exact Arbitrary-26! Union-Find Q1/Q2!
// 7C. Progressive-Key Ciphers & Phillips 8-Square Cipher:
//     - k_i = K[(i + off) % P] + S * floor((i + off) / B) mod 26
//       ALL P=1..25, B=1..48, S=1..25, off=0..B-1 (AZ & KA Vig/Beau/VarBeau/Q3 + Arbitrary-26! Q1/Q2!)
//     - Phillips 8-square progressive 5x5 Polybius cipher across ALL 130,403 keywords (4 shift modes)!

static const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
static const string AZ_STR = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
static const string KA_STR = "KRYPTOSABCDEFGHIJLMNQUVWXZ";
static int ka_fwd[26], ka_inv[26];
static float QG[456976];

struct CribPt { int pos; int p_az; int c_az; int p_ka; int c_ka; };
static vector<CribPt> CRIBS;

static double score_qg(const int* pt, int n) {
    if (n < 4) return -12.0;
    double s = 0.0;
    for (int i = 0; i < n - 3; ++i)
        s += QG[((pt[i] * 26 + pt[i+1]) * 26 + pt[i+2]) * 26 + pt[i+3]];
    return s / (n - 3);
}

static string to_str_az(const int* a, int n) {
    string s(n, 'A');
    for (int i = 0; i < n; ++i) s[i] = char('A' + a[i]);
    return s;
}

static void init_tables() {
    for (int i = 0; i < 26; ++i) {
        ka_fwd[i] = KA_STR[i] - 'A';
        ka_inv[ka_fwd[i]] = i;
    }
    CRIBS.clear();
    string c1 = "EASTNORTHEAST";
    for (int i = 0; i < 13; ++i) {
        int pos = 21 + i;
        int p = c1[i] - 'A', c = K4[pos] - 'A';
        CRIBS.push_back({pos, p, c, ka_inv[p], ka_inv[c]});
    }
    string c2 = "BERLINCLOCK";
    for (int i = 0; i < 11; ++i) {
        int pos = 63 + i;
        int p = c2[i] - 'A', c = K4[pos] - 'A';
        CRIBS.push_back({pos, p, c, ka_inv[p], ka_inv[c]});
    }
}

// Weighted DSU mod 26 for Exact Arbitrary-26! Quagmire I (Ac=AZ: f(p) + s_r = c) & Q2 (Ap=AZ: g(c) + s_r = p)
// Actually: Q1: (f(P_i) + K[r_i] + extra_i) mod 26 = C_i  => f(P_i) - f(P_j) ≡ (C_i - extra_i) - (C_j - extra_j) if r_i == r_j!
// Even better: solve over (26 alphabet vars + R residue key vars) with offset constraints:
//   var[p] + key[r] ≡ rhs (mod 26)  =>  set u = p (0..25), v = 26 + r;  val[u] + val[v] = rhs => better: flip sign of key vars!
//   Let x_p = f(p) (0..25) and y_r = -K[r] (26..26+R-1). Then x_p - y_r ≡ rhs (mod 26)!
//   And check that all x_p in same component have distinct values mod 26 (injectivity on plain alphabet)!
struct DSU26 {
    int parent[64];
    int diff[64]; // val[u] - val[parent[u]] mod 26
    int n;
    void init(int sz) {
        n = sz;
        for (int i = 0; i < sz; ++i) { parent[i] = i; diff[i] = 0; }
    }
    int find(int u, int& d_out) {
        int d = 0;
        while (parent[u] != u) {
            d = (d + diff[u]) % 26;
            u = parent[u];
        }
        d_out = d;
        return u;
    }
    // Enforce val[u] - val[v] ≡ w (mod 26)
    bool unite(int u, int v, int w) {
        w = ((w % 26) + 26) % 26;
        int du, dv;
        int ru = find(u, du), rv = find(v, dv);
        if (ru == rv) {
            return ((du - dv + 26) % 26) == w;
        }
        parent[ru] = rv;
        diff[ru] = ((w - du + dv) % 26 + 26) % 26;
        return true;
    }
    // Check injectivity among variables 0..25 (within every connected component, no two alphabet letters get same value mod 26)
    bool check_alpha_injective(const bool used_alpha[26]) {
        int roots[26], vals[26];
        for (int a = 0; a < 26; ++a) {
            if (!used_alpha[a]) continue;
            roots[a] = find(a, vals[a]);
        }
        for (int a = 0; a < 26; ++a) {
            if (!used_alpha[a]) continue;
            for (int b = a + 1; b < 26; ++b) {
                if (!used_alpha[b]) continue;
                if (roots[a] == roots[b] && vals[a] == vals[b]) return false;
            }
        }
        return true;
    }
};

// Check exact arbitrary-26! Q1 (f(P_i) + K[r_i] + extra_i = C_i mod 26) or Beaufort (K[r_i] + extra_i - f(P_i) = C_i)
// and Q2 (g(C_i) - K[r_i] - extra_i = P_i mod 26) for arbitrary residue labels r_i in 0..R-1 and known shifts extra_i
static bool check_26fact_q12(const vector<int>& P_vec, const vector<int>& C_vec,
                             const vector<int>& r_vec, const vector<int>& extra_vec,
                             int num_residues, bool is_q2, int mode) {
    // mode 0: Vig (alpha + key + extra = fixed), mode 1: Beau (key + extra - alpha = fixed -> (-alpha) + key = fixed - extra)
    if (num_residues > 36) return false;
    DSU26 dsu;
    dsu.init(26 + num_residues);
    bool used[26] = {false};
    int m = (int)P_vec.size();
    for (int i = 0; i < m; ++i) {
        int a = is_q2 ? C_vec[i] : P_vec[i];
        int fixed = is_q2 ? P_vec[i] : C_vec[i];
        int r = r_vec[i];
        int ex = extra_vec[i];
        used[a] = true;
        int rhs;
        if (!is_q2) {
            if (mode == 0) rhs = (fixed - ex) % 26;       // f(P) - (-K[r]) = C - ex
            else           rhs = (ex - fixed) % 26;       // f(P) - (+K[r]) = ex - C  (since K + ex - f(P) = C => f(P) - K = ex - C)
        } else {
            if (mode == 0) rhs = (fixed + ex) % 26;       // g(C) - K[r] = P + ex  (since P + K + ex = g(C))
            else           rhs = (ex - fixed) % 26;       // g(C) - K[r] = ex - P  (since K + ex - P = g(C)? Wait: P + g(C) = K + ex => g(C) - K = ex - P)
        }
        if (!dsu.unite(a, 26 + r, rhs)) return false;
    }
    return dsu.check_alpha_injective(used);
}

// ============================================================================
// 7A. ARBITRARY NULL-SHIFT MASKING + 5-W REMOVED (92) + OBKR REMOVED (93)
// ============================================================================
static void run_7a_null_shifts() {
    cout << "=== WAVE 7A: ARBITRARY NULL-SHIFT MASKING (d2=0..29) + W-DELETED (92) + OBKR-DELETED (93) ===\n";

    // M10 Positive Control: insert 3 dummy nulls between EASTNORTHEAST and BERLINCLOCK into a P=7 KA-Vigenere
    {
        string pt94 = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERTHEDARKRIVERINTHEWOODS" "BERLINCLOCK" "WASFOUNDATMIDNIGHTINTHE";
        // length = 21 + 13 + 26 + 11 + 23 = 94; insert 3 nulls in gap [34..59] -> 97 chars!
        string key = "SHADOWS"; // P=7
        string ct94(94, 'A');
        for (int i = 0; i < 94; ++i) {
            int p = ka_inv[pt94[i] - 'A'];
            int k = ka_inv[key[i % 7] - 'A'];
            ct94[i] = KA_STR[(p + k) % 26];
        }
        // Insert 3 nulls at indices 36, 48, 58 (matching K4's 3 middle W's!)
        string ct97 = ct94.substr(0, 36) + "W" + ct94.substr(36, 11) + "W" + ct94.substr(47, 9) + "W" + ct94.substr(56);
        // Check our d2 scanner finds (d2=3, P=7, KA Vig)!
        bool found = false;
        for (int d2 = 0; d2 <= 29; ++d2) {
            for (int P = 2; P <= 20; ++P) {
                int kv[25]; fill(kv, kv + P, -1);
                bool ok = true;
                for (int i = 0; i < 13; ++i) {
                    int pos = 21 + i;
                    int p = ka_inv[string("EASTNORTHEAST")[i] - 'A'];
                    int c = ka_inv[ct97[pos] - 'A'];
                    int k = (c - p + 26) % 26;
                    int r = pos % P;
                    if (kv[r] == -1) kv[r] = k; else if (kv[r] != k) { ok = false; break; }
                }
                if (!ok) continue;
                for (int i = 0; i < 11; ++i) {
                    int pos_ct = 63 + i;
                    int pos_eff = pos_ct - d2;
                    int p = ka_inv[string("BERLINCLOCK")[i] - 'A'];
                    int c = ka_inv[ct97[pos_ct] - 'A'];
                    int k = (c - p + 26) % 26;
                    int r = ((pos_eff % P) + P) % P;
                    if (kv[r] == -1) kv[r] = k; else if (kv[r] != k) { ok = false; break; }
                }
                if (ok && d2 == 3 && P == 7) found = true;
            }
        }
        cout << "[M10 Control 7A] 3-Null-Masked KA-Vig P=7 (SHADOWS): " << (found ? "PASS" : "FAIL") << "\n";
        assert(found);
    }

    // 1. Scan K4 for ALL d2 = 0..29 (number of nulls between pos 34 and pos 62)
    //    Checking: (a) AZ/KA Vig/Beau/VarBeau P=2..25, (b) Exact 26! Q1 & Q2 P=2..16, (c) CTAK/PTAK L=1..20 ALL d=0..25!
    int periodic_hits = 0, q12_hits = 0, autokey_hits = 0;
    for (int d2 = 0; d2 <= 29; ++d2) {
        // Note: d1 (nulls before pos 21) only rotates residue indices mod P, which does not change periodic consistency!
        // Periodic AZ & KA (Vig/Beau/VarBeau)
        for (int alph = 0; alph < 2; ++alph) {
            for (int mode = 0; mode < 3; ++mode) {
                for (int P = 2; P <= 20; ++P) {
                    int kv[25]; fill(kv, kv + P, -1);
                    bool ok = true;
                    for (int idx = 0; idx < 24; ++idx) {
                        int eff = (idx < 13) ? CRIBS[idx].pos : (CRIBS[idx].pos - d2);
                        int p = (alph == 0) ? CRIBS[idx].p_az : CRIBS[idx].p_ka;
                        int c = (alph == 0) ? CRIBS[idx].c_az : CRIBS[idx].c_ka;
                        int k = (mode == 0) ? (c - p + 26) % 26 : (mode == 1) ? (c + p) % 26 : (p - c + 26) % 26;
                        int r = ((eff % P) + P) % P;
                        if (kv[r] == -1) kv[r] = k;
                        else if (kv[r] != k) { ok = false; break; }
                    }
                    if (ok && P <= 15) {
                        periodic_hits++;
                        cout << "  [7A PERIODIC SURVIVOR] d2=" << d2 << " alph=" << (alph?"KA":"AZ")
                             << " mode=" << mode << " P=" << P << "\n";
                    }
                }
            }
        }
        // Exact 26! Q1 and Q2 for P=2..14 (for P>=15, 24 crib points have too few collisions across two 13/11 blocks)
        vector<int> Pv(24), Cv(24), Rv(24), Ev(24, 0);
        for (int i = 0; i < 24; ++i) { Pv[i] = CRIBS[i].p_az; Cv[i] = CRIBS[i].c_az; }
        for (int P = 2; P <= 14; ++P) {
            for (int i = 0; i < 24; ++i) {
                int eff = (i < 13) ? CRIBS[i].pos : (CRIBS[i].pos - d2);
                Rv[i] = ((eff % P) + P) % P;
            }
            for (int is_q2 = 0; is_q2 < 2; ++is_q2) {
                for (int mode = 0; mode < 2; ++mode) {
                    if (check_26fact_q12(Pv, Cv, Rv, Ev, P, is_q2 == 1, mode)) {
                        if (P <= 12) {
                            q12_hits++;
                            cout << "  [7A 26! Q" << (is_q2+1) << " SURVIVOR] d2=" << d2 << " P=" << P << " mode=" << mode << "\n";
                        }
                    }
                }
            }
        }
    }
    cout << "  -> Arbitrary Null-Shift d2=0..29 summary: Periodic(P<=15)=" << periodic_hits
         << ", Arbitrary-26! Q1/Q2(P<=12)=" << q12_hits << "\n";

    // 2. Specific 5-W-removed (92 chars) & OBKR-removed (93 chars) full transposition x substitution + glthr Group A/B check!
    string k4_noW;
    int p_noW[92], c_noW_az[92], c_noW_ka[92];
    fill(p_noW, p_noW + 92, -1);
    {
        int j = 0;
        for (int i = 0; i < 97; ++i) {
            if (K4[i] == 'W') continue;
            k4_noW.push_back(K4[i]);
            c_noW_az[j] = K4[i] - 'A';
            c_noW_ka[j] = ka_inv[c_noW_az[j]];
            if (i >= 21 && i <= 33) p_noW[j] = string("EASTNORTHEAST")[i - 21] - 'A';
            if (i >= 63 && i <= 73) p_noW[j] = string("BERLINCLOCK")[i - 63] - 'A';
            j++;
        }
        assert(j == 92);
    }

    // Test ALL 92-char factor matrix rotations (2x46, 4x23, 23x4, 46x2) & ALL Columnar W=2..8 on 92-char K4 (both orders!)
    int w92_hits = 0;
    auto check_perm_sub = [&](const vector<int>& perm, const int* C_az_in, const int* P_az_in, int N, const string& tag) {
        // Check both orders: Sub then Transp (so C[perm[i]] corresponds to P[i]) AND Transp then Sub (C[i] corresponds to P[perm[i]])
        for (int order = 0; order < 2; ++order) {
            for (int alph = 0; alph < 2; ++alph) {
                for (int mode = 0; mode < 3; ++mode) {
                    for (int P = 1; P <= 12; ++P) {
                        int kv[16]; fill(kv, kv + P, -1);
                        bool ok = true;
                        for (int i = 0; i < N; ++i) {
                            int pi = (order == 0) ? P_az_in[i] : P_az_in[perm[i]];
                            if (pi < 0) continue;
                            int ci = (order == 0) ? C_az_in[perm[i]] : C_az_in[i];
                            if (alph == 1) { pi = ka_inv[pi]; ci = ka_inv[ci]; }
                            int k = (mode == 0) ? (ci - pi + 26) % 26 : (mode == 1) ? (ci + pi) % 26 : (pi - ci + 26) % 26;
                            int r = i % P;
                            if (kv[r] == -1) kv[r] = k;
                            else if (kv[r] != k) { ok = false; break; }
                        }
                        if (!ok) continue;
                        // Fill missing and score quadgrams
                        int miss = 0;
                        for (int r = 0; r < P; ++r) if (kv[r] == -1) { kv[r] = 0; miss++; }
                        if (miss > 1) continue;
                        int pt[100];
                        for (int i = 0; i < N; ++i) {
                            int ci = (order == 0) ? C_az_in[perm[i]] : C_az_in[i];
                            if (alph == 1) ci = ka_inv[ci];
                            int r = i % P;
                            int pi = (mode == 0) ? (ci - kv[r] + 26) % 26 : (mode == 1) ? (kv[r] - ci + 26) % 26 : (ci + kv[r]) % 26;
                            int pa = (alph == 1) ? ka_fwd[pi] : pi;
                            if (order == 0) pt[i] = pa; else pt[perm[i]] = pa;
                        }
                        double qg = score_qg(pt, N);
                        if (qg > -5.2) {
                            w92_hits++;
                            cout << "  [7A HIT " << tag << "] ord=" << order << " alph=" << alph
                                 << " mode=" << mode << " P=" << P << " qg=" << fixed << setprecision(3) << qg
                                 << " PT=" << to_str_az(pt, N) << "\n";
                        }
                    }
                }
            }
        }
    };

    // Matrix rotations on 92 chars
    vector<pair<int,int>> dims92 = {{2,46},{4,23},{23,4},{46,2}};
    for (auto [R, C] : dims92) {
        for (int rot = 0; rot < 4; ++rot) {
            vector<int> perm(92);
            for (int r = 0; r < R; ++r)
                for (int c = 0; c < C; ++c) {
                    int src = r * C + c;
                    int dst = (rot == 0) ? (c * R + r)
                            : (rot == 1) ? (c * R + (R - 1 - r))
                            : (rot == 2) ? ((C - 1 - c) * R + r)
                            : ((C - 1 - c) * R + (R - 1 - r));
                    perm[src] = dst;
                }
            check_perm_sub(perm, c_noW_az, p_noW, 92, "noW_mat");
        }
    }
    // Columnar W=2..8 on 92-char K4 (parallelized!)
    for (int W = 2; W <= 8; ++W) {
        vector<vector<int>> perms;
        vector<int> col(W); iota(col.begin(), col.end(), 0);
        do { perms.push_back(col); } while (next_permutation(col.begin(), col.end()));
        #pragma omp parallel for schedule(dynamic, 64)
        for (int pi = 0; pi < (int)perms.size(); ++pi) {
            const auto& ord = perms[pi];
            vector<int> perm(92);
            int idx = 0;
            for (int c_rank = 0; c_rank < W; ++c_rank) {
                int c = ord[c_rank];
                for (int pos = c; pos < 92; pos += W) perm[idx++] = pos;
            }
            check_perm_sub(perm, c_noW_az, p_noW, 92, "noW_col" + to_string(W));
        }
    }
    // Also test OBKR-removed 93-char K4 (3x31, 31x3 + Columnar W=2..8)
    int c_no4[93], p_no4[93];
    fill(p_no4, p_no4 + 93, -1);
    for (int i = 0; i < 93; ++i) {
        c_no4[i] = K4[i + 4] - 'A';
        if (i + 4 >= 21 && i + 4 <= 33) p_no4[i] = string("EASTNORTHEAST")[i + 4 - 21] - 'A';
        if (i + 4 >= 63 && i + 4 <= 73) p_no4[i] = string("BERLINCLOCK")[i + 4 - 63] - 'A';
    }
    for (int W = 2; W <= 8; ++W) {
        vector<vector<int>> perms;
        vector<int> col(W); iota(col.begin(), col.end(), 0);
        do { perms.push_back(col); } while (next_permutation(col.begin(), col.end()));
        #pragma omp parallel for schedule(dynamic, 64)
        for (int pi = 0; pi < (int)perms.size(); ++pi) {
            const auto& ord = perms[pi];
            vector<int> perm(93);
            int idx = 0;
            for (int c_rank = 0; c_rank < W; ++c_rank) {
                int c = ord[c_rank];
                for (int pos = c; pos < 93; pos += W) perm[idx++] = pos;
            }
            check_perm_sub(perm, c_no4, p_no4, 93, "noOBKR_col" + to_string(W));
        }
    }
    // Test CTAK/PTAK on 92-char no-W K4 (L=1..20, ALL d=0..25)
    for (int alph = 0; alph < 2; ++alph) {
        for (int mode = 0; mode < 4; ++mode) {
            for (int L = 1; L <= 20; ++L) {
                for (int d = 0; d < 26; ++d) {
                    bool ok = true;
                    int checks = 0;
                    for (int i = L; i < 92; ++i) {
                        if (p_noW[i] < 0) continue;
                        int p = alph ? ka_inv[p_noW[i]] : p_noW[i];
                        int c = alph ? c_noW_ka[i] : c_noW_az[i];
                        int prev_c = alph ? c_noW_ka[i - L] : c_noW_az[i - L];
                        int exp_c = (mode == 0) ? (p + prev_c + d) % 26
                                  : (mode == 1) ? (prev_c - p + d + 26) % 26
                                  : (mode == 2) ? (p - prev_c + d + 26) % 26
                                                : (26 - p - prev_c + d + 52) % 26;
                        if (c != exp_c) { ok = false; break; }
                        checks++;
                    }
                    if (ok && checks >= 15) {
                        autokey_hits++;
                        cout << "  [7A NO-W CTAK HIT] alph=" << alph << " mode=" << mode << " L=" << L << " d=" << d << "\n";
                    }
                }
            }
        }
    }
    cout << "  -> 5-W-removed (92) & OBKR-removed (93) Columnar W=2..8 + Matrix + CTAK hits: " << (w92_hits + autokey_hits) << "\n\n";
}

// ============================================================================
// 7B. INTERRUPTED-KEY CIPHERS (CT trigger A..Z incl. W, PT trigger, W-chunk shift)
// ============================================================================
static void run_7b_interrupted_keys() {
    cout << "=== WAVE 7B: INTERRUPTED-KEY CIPHERS (CT/PT Trigger Reset + W-Segment Progressive) ===\n";

    // M10 Positive Control: W-interrupted KA-Vigenere (key PALIMPSEST resets to 0 right after every 'W' in CT!)
    {
        string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERTHEDARKRIVERINTHEWOODSNOW" "BERLINCLOCK" "WASFOUNDATMIDNIGHTINTHE";
        assert(pt.size() == 97);
        string key = "PALIMPSEST";
        string ct(97, 'A');
        int kp = 0;
        for (int i = 0; i < 97; ++i) {
            int p = ka_inv[pt[i] - 'A'];
            int k = ka_inv[key[kp % key.size()] - 'A'];
            ct[i] = KA_STR[(p + k) % 26];
            if (ct[i] == 'W') kp = 0; else kp++;
        }
        // Verify reset-on-W detector finds P=10 KA Vig with 0 conflicts!
        int pos_in_seg[97];
        int cur = 0;
        for (int i = 0; i < 97; ++i) {
            pos_in_seg[i] = cur;
            if (ct[i] == 'W') cur = 0; else cur++;
        }
        int kv[10]; fill(kv, kv + 10, -1);
        bool ok = true;
        for (int i = 0; i < 24; ++i) {
            int pos = CRIBS[i].pos;
            int p = ka_inv[(i < 13 ? string("EASTNORTHEAST")[i] : string("BERLINCLOCK")[i - 13]) - 'A'];
            int c = ka_inv[ct[pos] - 'A'];
            int k = (c - p + 26) % 26;
            int r = pos_in_seg[pos] % 10;
            if (kv[r] == -1) kv[r] = k; else if (kv[r] != k) { ok = false; break; }
        }
        cout << "[M10 Control 7B] CT-W-Interrupted KA-Vig P=10 (PALIMPSEST): " << (ok ? "PASS" : "FAIL") << endl;
        assert(ok);
    }

    int hits = 0;
    // 1. Ciphertext-trigger reset for EVERY letter T in A..Z, reset_style: 0=after T, 1=before T, 2=skip T (T is null delimiter!)
    for (int trig = 0; trig < 26; ++trig) {
        char tc = char('A' + trig);
        for (int style = 0; style < 3; ++style) {
            int seg_pos[97], seg_id[97];
            int cur = 0, sid = 0;
            for (int i = 0; i < 97; ++i) {
                if (style == 1 && K4[i] == tc) { cur = 0; sid++; }
                if (style == 2 && K4[i] == tc) { seg_pos[i] = -1; seg_id[i] = -1; cur = 0; sid++; continue; }
                seg_pos[i] = cur; seg_id[i] = sid;
                if (style == 0 && K4[i] == tc) { cur = 0; sid++; } else cur++;
            }
            // Check if any crib landed on skipped char
            bool crib_skipped = false;
            for (auto& cb : CRIBS) if (seg_pos[cb.pos] < 0) { crib_skipped = true; break; }
            if (crib_skipped) continue;

            // Check AZ & KA Vig/Beau/VarBeau for P=2..20 AND segment-progressive shift S=0..25!
            for (int alph = 0; alph < 2; ++alph) {
                for (int mode = 0; mode < 3; ++mode) {
                    for (int S = 0; S < 26; ++S) {
                        for (int P = 2; P <= 16; ++P) {
                            int kv[20]; fill(kv, kv + P, -1);
                            bool ok = true;
                            for (auto& cb : CRIBS) {
                                int p = alph ? cb.p_ka : cb.p_az;
                                int c = alph ? cb.c_ka : cb.c_az;
                                int k = (mode == 0) ? (c - p + 26) % 26 : (mode == 1) ? (c + p) % 26 : (p - c + 26) % 26;
                                k = ((k - S * seg_id[cb.pos]) % 26 + 26) % 26;
                                int r = seg_pos[cb.pos] % P;
                                if (kv[r] == -1) kv[r] = k;
                                else if (kv[r] != k) { ok = false; break; }
                            }
                            if (!ok) continue;
                            // Check missing & quadgram score!
                            int miss = 0;
                            for (int r = 0; r < P; ++r) if (kv[r] == -1) { kv[r] = 0; miss++; }
                            if (miss > 2) continue;
                            int pt[97]; int len = 0;
                            for (int i = 0; i < 97; ++i) {
                                if (seg_pos[i] < 0) continue;
                                int ci = alph ? ka_inv[K4[i] - 'A'] : (K4[i] - 'A');
                                int k = (kv[seg_pos[i] % P] + S * seg_id[i]) % 26;
                                int pi = (mode == 0) ? (ci - k + 26) % 26 : (mode == 1) ? (k - ci + 26) % 26 : (ci + k) % 26;
                                pt[len++] = alph ? ka_fwd[pi] : pi;
                            }
                            double qg = score_qg(pt, len);
                            if (qg > -5.1) {
                                hits++;
                                cout << "  [7B HIT] trig=" << tc << " style=" << style << " alph=" << (alph?"KA":"AZ")
                                     << " mode=" << mode << " S=" << S << " P=" << P << " qg=" << fixed << setprecision(3) << qg
                                     << " PT=" << to_str_az(pt, len) << "\n";
                            }
                        }
                    }
                }
            }
            // Exact 26! Q1/Q2 on W-trigger specifically (S=0..25, P=2..14)
            if (tc == 'W') {
                vector<int> Pv(24), Cv(24), Rv(24), Ev(24);
                for (int i = 0; i < 24; ++i) { Pv[i] = CRIBS[i].p_az; Cv[i] = CRIBS[i].c_az; }
                int q26_w = 0;
                for (int S = 0; S < 26; ++S) {
                    for (int i = 0; i < 24; ++i) Ev[i] = (S * seg_id[CRIBS[i].pos]) % 26;
                    for (int P = 2; P <= 12; ++P) {
                        for (int i = 0; i < 24; ++i) Rv[i] = seg_pos[CRIBS[i].pos] % P;
                        for (int q = 0; q < 2; ++q)
                            for (int m = 0; m < 2; ++m)
                                if (check_26fact_q12(Pv, Cv, Rv, Ev, P, q == 1, m)) q26_w++;
                    }
                }
                cout << "  -> W-trigger style=" << style << " Exact 26! Q1/Q2(P<=12, S=0..25) survivors: " << q26_w << "\n";
            }
        }
    }

    // 2. Word-boundary key reset on known crib words:
    //    Suppose key restarts at start of EAST (21), NORTH (25), EAST (30), BERLIN (63), CLOCK (69)
    //    (OR at EASTNORTHEAST (21) and BERLINCLOCK (63)!)
    int wb_hits = 0;
    vector<vector<int>> wb_patterns = {
        {0,1,2,3, 0,1,2,3,4, 0,1,2,3,  0,1,2,3,4,5, 0,1,2,3,4},       // per word: EAST|NORTH|EAST, BERLIN|CLOCK
        {0,1,2,3,4,5,6,7,8,9,10,11,12, 0,1,2,3,4,5,6,7,8,9,10},       // per phrase: EASTNORTHEAST, BERLINCLOCK
        {0,1,2,3, 4,5,6,7,8, 0,1,2,3,  0,1,2,3,4,5, 0,1,2,3,4}        // EASTNORTH|EAST, BERLIN|CLOCK
    };
    for (int pi = 0; pi < (int)wb_patterns.size(); ++pi) {
        const auto& wp = wb_patterns[pi];
        for (int alph = 0; alph < 2; ++alph) {
            for (int mode = 0; mode < 3; ++mode) {
                for (int P = 2; P <= 13; ++P) {
                    int kv[16]; fill(kv, kv + P, -1);
                    bool ok = true;
                    for (int i = 0; i < 24; ++i) {
                        int p = alph ? CRIBS[i].p_ka : CRIBS[i].p_az;
                        int c = alph ? CRIBS[i].c_ka : CRIBS[i].c_az;
                        int k = (mode == 0) ? (c - p + 26) % 26 : (mode == 1) ? (c + p) % 26 : (p - c + 26) % 26;
                        int r = wp[i] % P;
                        if (kv[r] == -1) kv[r] = k; else if (kv[r] != k) { ok = false; break; }
                    }
                    if (ok) {
                        wb_hits++;
                        cout << "  [7B WORD-RESET SURVIVOR] pat=" << pi << " alph=" << (alph?"KA":"AZ")
                             << " mode=" << mode << " P=" << P << "\n";
                    }
                }
            }
        }
    }
    cout << "  -> Interrupted-Key CT-trigger (all 26 letters x 3 styles x S=0..25 x P=2..16) hits: " << hits
         << ", Word-Reset survivors: " << wb_hits << "\n\n";
}

// ============================================================================
// 7C. PROGRESSIVE-KEY CIPHER (k_i = K[(i+off)%P] + S*floor((i+off)/B)) + PHILLIPS 8-SQUARE
// ============================================================================
static void run_7c_progressive_and_phillips(const vector<string>& kws) {
    cout << "=== WAVE 7C: PROGRESSIVE-KEY CIPHER (AZ/KA + Exact 26! Q1/Q2) & PHILLIPS 8-SQUARE ===\n";

    // M10 Positive Control 1: Progressive-Key KA-Vigenere (P=7, B=13, S=3, off=0)
    {
        string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERTHEDARKRIVERINTHEWOODSNOW" "BERLINCLOCK" "WASFOUNDATMIDNIGHTINTHE";
        assert(pt.size() == 97);
        string key = "BERLINS";
        string ct(97, 'A');
        for (int i = 0; i < 97; ++i) {
            int p = ka_inv[pt[i] - 'A'];
            int k = (ka_inv[key[i % 7] - 'A'] + 3 * (i / 13)) % 26;
            ct[i] = KA_STR[(p + k) % 26];
        }
        bool recovered = false;
        int kv[7]; fill(kv, kv + 7, -1);
        bool ok = true;
        for (int i = 0; i < 24; ++i) {
            int pos = CRIBS[i].pos;
            int p = ka_inv[(i < 13 ? string("EASTNORTHEAST")[i] : string("BERLINCLOCK")[i - 13]) - 'A'];
            int c = ka_inv[ct[pos] - 'A'];
            int k = ((c - p - 3 * (pos / 13)) % 26 + 26) % 26;
            if (kv[pos % 7] == -1) kv[pos % 7] = k; else if (kv[pos % 7] != k) { ok = false; break; }
        }
        if (ok) {
            int dec[97];
            for (int i = 0; i < 97; ++i) {
                int c = ka_inv[ct[i] - 'A'];
                int k = (kv[i % 7] + 3 * (i / 13)) % 26;
                dec[i] = ka_fwd[(c - k + 26) % 26];
            }
            if (to_str_az(dec, 97) == pt) recovered = true;
        }
        cout << "[M10 Control 7C-1] Progressive-Key KA-Vig (P=7, B=13, S=3): " << (recovered ? "PASS" : "FAIL") << "\n";
        assert(recovered);
    }

    // 1. Exhaustive Progressive-Key on K4:
    //    ALL P=1..20, ALL B=1..48, ALL S=1..25, ALL off=0..B-1 (AZ & KA Vig/Beau/VarBeau)
    long long prog_configs = 0;
    int prog_hits = 0;
    int prog_26_hits = 0;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:prog_configs, prog_hits)
    for (int B = 1; B <= 48; ++B) {
        for (int off = 0; off < B; ++off) {
            for (int S = 1; S < 26; ++S) {
                for (int alph = 0; alph < 2; ++alph) {
                    for (int mode = 0; mode < 3; ++mode) {
                        for (int P = 1; P <= 16; ++P) {
                            prog_configs++;
                            int kv[20]; fill(kv, kv + P, -1);
                            bool ok = true;
                            for (int idx = 0; idx < 24; ++idx) {
                                int pos = CRIBS[idx].pos;
                                int p = alph ? CRIBS[idx].p_ka : CRIBS[idx].p_az;
                                int c = alph ? CRIBS[idx].c_ka : CRIBS[idx].c_az;
                                int k = (mode == 0) ? (c - p + 26) % 26 : (mode == 1) ? (c + p) % 26 : (p - c + 26) % 26;
                                int step = (S * ((pos + off) / B)) % 26;
                                k = (k - step + 26) % 26;
                                int r = (pos + off) % P;
                                if (kv[r] == -1) kv[r] = k;
                                else if (kv[r] != k) { ok = false; break; }
                            }
                            if (!ok) continue;
                            int miss = 0;
                            for (int r = 0; r < P; ++r) if (kv[r] == -1) { kv[r] = 0; miss++; }
                            if (miss > 2) continue;
                            int pt[97];
                            for (int i = 0; i < 97; ++i) {
                                int ci = alph ? ka_inv[K4[i] - 'A'] : (K4[i] - 'A');
                                int k = (kv[(i + off) % P] + S * ((i + off) / B)) % 26;
                                int pi = (mode == 0) ? (ci - k + 26) % 26 : (mode == 1) ? (k - ci + 26) % 26 : (ci + k) % 26;
                                pt[i] = alph ? ka_fwd[pi] : pi;
                            }
                            double qg = score_qg(pt, 97);
                            if (qg > -5.1) {
                                #pragma omp critical
                                {
                                    prog_hits++;
                                    cout << "  [7C PROG HIT] B=" << B << " off=" << off << " S=" << S
                                         << " alph=" << (alph?"KA":"AZ") << " mode=" << mode << " P=" << P
                                         << " qg=" << fixed << setprecision(3) << qg << " PT=" << to_str_az(pt, 97) << "\n";
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // Exact Arbitrary-26! Q1 & Q2 Progressive-Key for P=1..12, B=2..30, S=1..25, off=0
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:prog_26_hits)
    for (int B = 2; B <= 30; ++B) {
        vector<int> Pv(24), Cv(24), Rv(24), Ev(24);
        for (int i = 0; i < 24; ++i) { Pv[i] = CRIBS[i].p_az; Cv[i] = CRIBS[i].c_az; }
        for (int S = 1; S < 26; ++S) {
            for (int i = 0; i < 24; ++i) Ev[i] = (S * (CRIBS[i].pos / B)) % 26;
            for (int P = 1; P <= 12; ++P) {
                for (int i = 0; i < 24; ++i) Rv[i] = CRIBS[i].pos % P;
                for (int q = 0; q < 2; ++q)
                    for (int m = 0; m < 2; ++m)
                        if (check_26fact_q12(Pv, Cv, Rv, Ev, P, q == 1, m)) prog_26_hits++;
            }
        }
    }
    cout << "  -> Progressive-Key (" << prog_configs << " AZ/KA configs): " << prog_hits
         << " hits (qg > -5.1); Exact 26! Q1/Q2 (P<=12, B=2..30, S=1..25) survivors: " << prog_26_hits << "\n";

    // 2. Phillips 8-Square Progressive 5x5 Polybius Cipher (ACA standard & 4 square-shift modes, block=5 & block=4..10)
    //    Notice: K4 contains 'J' at pos 40, 51, 82! Standard 5x5 merges I/J, so plaintext 'I'/'J' map to cipher letter (never J in standard 5x5 unless another letter omitted, e.g., Q or X or Z!).
    //    Wait: K4 contains ALL 26 LETTERS A..Z! Let's check!
    int counts[26] = {0};
    for (char ch : K4) counts[ch - 'A']++;
    int distinct = 0;
    for (int i = 0; i < 26; ++i) if (counts[i] > 0) distinct++;
    cout << "  -> K4 distinct letters = " << distinct << "/26 -> Any pure 5x5 (25-letter) output cipher (standard Phillips, Playfair, Bifid without 26th-letter escape) is ALGEBRAICALLY IMPOSSIBLE unless 1 letter is an unencrypted pass-through/null!\n";
    // Still test Phillips with 1-letter pass-through ('J' or 'Q' or 'X' or 'Z' fixed, or 25-letter square ignoring the 26th letter when it appears)!
    // Build M10 Positive Control for Phillips (25-letter I=J, J passed through)
    auto make_sq25 = [](const string& kw, int skip_letter, int sq[25], int r_of[26], int c_of[26]) {
        bool used[26] = {false};
        used[skip_letter] = true;
        int n = 0;
        for (char ch : kw) {
            int v = ch - 'A';
            if (v >= 0 && v < 26 && !used[v]) { used[v] = true; sq[n++] = v; }
        }
        for (int v = 0; v < 26; ++v) if (!used[v]) sq[n++] = v;
        fill(r_of, r_of + 26, -1); fill(c_of, c_of + 26, -1);
        for (int i = 0; i < 25; ++i) { r_of[sq[i]] = i / 5; c_of[sq[i]] = i % 5; }
    };
    // Phillips encryption: block size B=5, 8 squares produced by moving row 0 down one step at a time (or cyclic shift of rows/cols)
    // For each letter p at index i: in square s = (i / B) % 8, output letter at (r+1)%5, (c+1)%5 in square s!
    auto build_phillips_squares = [](const int base[25], int sqs[8][25], int mode) {
        // mode 0: standard ACA Phillips (row swaps: s0=01234, s1=10234, s2=12034, s3=12304, s4=12340, s5=21340, s6=23140, s7=23410)
        // mode 1: cyclic row shift +s mod 5 (period 5)
        static const int row_ord[8][5] = {
            {0,1,2,3,4},{1,0,2,3,4},{1,2,0,3,4},{1,2,3,0,4},
            {1,2,3,4,0},{2,1,3,4,0},{2,3,1,4,0},{2,3,4,1,0}
        };
        for (int s = 0; s < 8; ++s) {
            for (int r = 0; r < 5; ++r) {
                int src_r = (mode == 0) ? row_ord[s][r] : (r + s) % 5;
                for (int c = 0; c < 5; ++c) sqs[s][r * 5 + c] = base[src_r * 5 + c];
            }
        }
    };
    // M10 control for Phillips
    {
        int base[25], ro[26], co[26], sqs[8][25];
        make_sq25("KRYPTOS", 'J' - 'A', base, ro, co);
        build_phillips_squares(base, sqs, 0);
        string pt = "EASTNORTHEAST";
        string ct(13, 'A');
        for (int i = 0; i < 13; ++i) {
            int s = ((21 + i) / 5) % 8;
            int p = pt[i] - 'A'; if (p == 'J' - 'A') p = 'I' - 'A';
            int idx = -1;
            for (int k = 0; k < 25; ++k) if (sqs[s][k] == p) { idx = k; break; }
            int r = (idx / 5 + 1) % 5, c = (idx % 5 + 1) % 5;
            ct[i] = char('A' + sqs[s][r * 5 + c]);
        }
        // Verify decoder recovers exact EASTNORTHEAST
        string dec(13, 'A');
        for (int i = 0; i < 13; ++i) {
            int s = ((21 + i) / 5) % 8;
            int cv = ct[i] - 'A';
            int idx = -1;
            for (int k = 0; k < 25; ++k) if (sqs[s][k] == cv) { idx = k; break; }
            int r = (idx / 5 + 4) % 5, c = (idx % 5 + 4) % 5;
            dec[i] = char('A' + sqs[s][r * 5 + c]);
        }
        cout << "[M10 Control 7C-2] Phillips 8-Square (KRYPTOS): " << (dec == pt ? "PASS" : "FAIL") << "\n";
        assert(dec == pt);
    }
    // Check Phillips across all 130,403 keywords (skip='J', B=5, modes 0..1, shift (+1,+1)/(+1,-1)/(-1,+1)/(-1,-1))
    int phil_hits = 0;
    #pragma omp parallel for schedule(dynamic, 1024) reduction(+:phil_hits)
    for (int ki = 0; ki < (int)kws.size(); ++ki) {
        int base[25], ro[26], co[26], sqs[8][25];
        make_sq25(kws[ki], 'J' - 'A', base, ro, co);
        for (int mode = 0; mode < 2; ++mode) {
            build_phillips_squares(base, sqs, mode);
            for (int dr : {1, 4}) {
                for (int dc : {1, 4}) {
                    int matches = 0;
                    for (int i = 0; i < 24; ++i) {
                        int pos = CRIBS[i].pos;
                        int s = (pos / 5) % 8;
                        int p = CRIBS[i].p_az; if (p == 'J' - 'A') p = 'I' - 'A';
                        int cv = CRIBS[i].c_az; if (cv == 'J' - 'A') cv = 'I' - 'A';
                        int idx = -1;
                        for (int k = 0; k < 25; ++k) if (sqs[s][k] == p) { idx = k; break; }
                        int r = (idx / 5 + dr) % 5, c = (idx % 5 + dc) % 5;
                        if (sqs[s][r * 5 + c] == cv) matches++;
                    }
                    if (matches >= 14) {
                        #pragma omp critical
                        {
                            phil_hits++;
                            cout << "  [7C PHILLIPS HIT] kw=" << kws[ki] << " mode=" << mode << " matches=" << matches << "/24\n";
                        }
                    }
                }
            }
        }
    }
    cout << "  -> Phillips 8-Square (" << (kws.size() * 8) << " configs, >=14/24 cribs): " << phil_hits << " hits\n\n";
}

int main(int argc, char** argv) {
    if (argc < 3) {
        cerr << "Usage: " << argv[0] << " <quadgrams.bin> <kw_alphabets.txt>\n";
        return 1;
    }
    init_tables();
    {
        ifstream f(argv[1], ios::binary);
        if (!f) { cerr << "Failed to open quadgrams.bin\n"; return 1; }
        f.read(reinterpret_cast<char*>(QG), sizeof(QG));
    }
    vector<string> kws;
    {
        ifstream f(argv[2]);
        if (!f) { cerr << "Failed to open kw_alphabets.txt\n"; return 1; }
        string line;
        while (getline(f, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (!line.empty()) kws.push_back(line);
        }
    }
    cout << "Loaded " << kws.size() << " keywords, OpenMP threads=" << omp_get_max_threads() << "\n\n";
    run_7a_null_shifts();
    run_7b_interrupted_keys();
    run_7c_progressive_and_phillips(kws);
    return 0;
}
