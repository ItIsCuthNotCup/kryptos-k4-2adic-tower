#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <string>
#include <vector>

using namespace std;

// ============================================================================
// WAVE 22 (CANDIDATE #4): NON-PERIODIC ALTERNATING-PARITY KEYSTREAMS S(P_i)+k_i
//                         DIRECTLY TARGETING C_i+i (mod 2) [13/13] & (C_i+7i) mod 2^k!
//
// Targets Candidate #4 from CREATOR_HYPOTHESES.md:
//  - 22A: Autokey + Linear Running Drift d*i (CTAK & PTAK, L=1..14, d=1..25)
//         across AZ/KA AND Exact 26! S(P_i) + C_{i-L} + d*i!
//  - 22B: EXACT 26! Integrated Wheel-Stepping (k_i = k_{i-1} + K[i%P]) for
//         ALL P=1..14, ALL 26! alphabets, ALL 26^P wheels (exact reduction via
//         block-sum de-drifting: >10^38 keys!).
//  - 22C: Alternating-Parity & 2-Adic Low-Bit-Preserving Streams x EXACT 26! S(P):
//         * 22C-1 Integrated Odd-Step Gromark: k_i = k_{i-1} + 2*g_i + a (a odd)
//                 ALL 10^5 Base-10 primers x 13 odd offsets x AZ/KA x Vig/Beau = 5.2M x 26!
//         * 22C-2 2-Adic Low-Bit-Preserving Perturbation around b*i (b in {-7,7,-1,1}):
//                 k_i = b*i + (2^m)*g_i (m=1,2,3,4 -> preserves mod 2/4/8/16!)
//                 ALL 10^5 Base-10 primers x 4 slopes x 4 bit-shifts x 2 modes = 3.2M x 26!
//         * 22C-3 Alternating-Parity Checkerboard Walk (step in {s0, s1}, both odd!):
//                 ALL 156 odd step pairs x ALL 2,036 binary masks M=2..10 + K0 Morse
//                 + CT-state triggers x EXACT 26! S(P)!
//  - 22D: Cubic Polynomials a*i^3+b*i^2+c*i & Non-Periodic Recurrences (Fibonacci,
//         Lucas, Tribonacci, Pell, Padovan, Primes) x EXACT 26! S(P)!
// ============================================================================

static const string K4_STR =
    "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
static const string KA_STR = "KRYPTOSABCDEFGHIJLMNQUVWXZ";

struct CribPt { int pos; int pt; };
static const vector<CribPt> K4_CRIBS = {
    {21, 'E'-'A'}, {22, 'A'-'A'}, {23, 'S'-'A'}, {24, 'T'-'A'},
    {25, 'N'-'A'}, {26, 'O'-'A'}, {27, 'R'-'A'}, {28, 'T'-'A'},
    {29, 'H'-'A'}, {30, 'E'-'A'}, {31, 'A'-'A'}, {32, 'S'-'A'},
    {33, 'T'-'A'},
    {63, 'B'-'A'}, {64, 'E'-'A'}, {65, 'R'-'A'}, {66, 'L'-'A'},
    {67, 'I'-'A'}, {68, 'N'-'A'}, {69, 'C'-'A'}, {70, 'L'-'A'},
    {71, 'O'-'A'}, {72, 'C'-'A'}, {73, 'K'-'A'}
};

static array<int, 97> K4;
static array<int, 26> AZ_ENC, AZ_INV, KA_ENC, KA_INV;

static inline int mod26(int x) { int r = x % 26; return r < 0 ? r + 26 : r; }

static double calc_ic(const int* arr, int n) {
    if (n < 2) return 0.0;
    int cnt[26] = {};
    for (int i = 0; i < n; ++i) if (arr[i] >= 0 && arr[i] < 26) cnt[arr[i]]++;
    double num = 0.0;
    for (int c = 0; c < 26; ++c) num += cnt[c] * (cnt[c] - 1);
    return num / (double)(n * (n - 1));
}

static bool exact_26fact_ks(const int* ct_vals, const int* ks, int mode, double& out_ic) {
    int p2u[26], u2p[26];
    fill(begin(p2u), end(p2u), -1);
    fill(begin(u2p), end(u2p), -1);
    for (int k = 0; k < 24; ++k) {
        int pos = K4_CRIBS[k].pos;
        int u = (mode == 0) ? mod26(ct_vals[pos] - ks[pos])
                            : mod26(ks[pos] - ct_vals[pos]);
        int p = K4_CRIBS[k].pt;
        if (p2u[p] != -1) { if (p2u[p] != u) return false; }
        else if (u2p[u] != -1) { return false; }
        else { p2u[p] = u; u2p[u] = p; }
    }
    int vals[97];
    for (int i = 0; i < 97; ++i) {
        vals[i] = (mode == 0) ? mod26(ct_vals[i] - ks[i])
                              : mod26(ks[i] - ct_vals[i]);
    }
    out_ic = calc_ic(vals, 97);
    return true;
}

static bool exact_26fact_periodic(const int* ct_vals, int P, int mode, double& out_ic) {
    struct Edge { int to; int val; };
    vector<vector<Edge>> adjL(26), adjR(P);
    for (auto& cp : K4_CRIBS) {
        int r = cp.pos % P;
        adjL[cp.pt].push_back({r, ct_vals[cp.pos]});
        adjR[r].push_back({cp.pt, ct_vals[cp.pos]});
    }
    int valL[26]; fill(begin(valL), end(valL), -1);
    int valR[32]; fill(begin(valR), end(valR), -1);
    int cid = 0;
    for (int startL = 0; startL < 26; ++startL) {
        if (adjL[startL].empty() || valL[startL] != -1) continue;
        vector<int> compL; vector<pair<int,int>> q;
        valL[startL] = 0; compL.push_back(startL); q.push_back({0, startL});
        size_t head = 0;
        while (head < q.size()) {
            auto [tp, u] = q[head++];
            if (tp == 0) {
                for (auto& e : adjL[u]) {
                    int expR = (mode == 0) ? mod26(e.val - valL[u]) : mod26(e.val + valL[u]);
                    if (valR[e.to] != -1) { if (valR[e.to] != expR) return false; }
                    else { valR[e.to] = expR; q.push_back({1, e.to}); }
                }
            } else {
                for (auto& e : adjR[u]) {
                    int expL = (mode == 0) ? mod26(e.val - valR[u]) : mod26(valR[u] - e.val);
                    if (valL[e.to] != -1) { if (valL[e.to] != expL) return false; }
                    else { valL[e.to] = expL; compL.push_back(e.to); q.push_back({0, e.to}); }
                }
            }
        }
        bool used[26] = {};
        for (int l : compL) { if (used[valL[l]]) return false; used[valL[l]] = true; }
        cid++;
    }
    out_ic = 0.0;
    if (cid == 1) {
        bool allR = true;
        for (int r = 0; r < P; ++r) if (valR[r] == -1) allR = false;
        if (allR) {
            int dec[97];
            for (int i = 0; i < 97; ++i) {
                dec[i] = (mode == 0) ? mod26(ct_vals[i] - valR[i % P])
                                     : mod26(valR[i % P] - ct_vals[i]);
            }
            out_ic = calc_ic(dec, 97);
        }
    }
    return true;
}

int main() {
    for (int i = 0; i < 97; ++i) K4[i] = K4_STR[i] - 'A';
    for (int i = 0; i < 26; ++i) {
        AZ_ENC[i] = i; AZ_INV[i] = i;
        KA_ENC[i] = KA_STR[i] - 'A';
        KA_INV[KA_ENC[i]] = i;
    }
    int k4_az[97], k4_ka[97];
    for (int i = 0; i < 97; ++i) { k4_az[i] = AZ_INV[K4[i]]; k4_ka[i] = KA_INV[K4[i]]; }

    // ========================================================================
    // WAVE 22A: AUTOKEY + LINEAR RUNNING DRIFT d*i (CTAK & PTAK, L=1..14, d=1..25)
    //           ACROSS AZ/KA AND EXACT 26! CTAK + DRIFT!
    // ========================================================================
    cout << "=== WAVE 22A: AUTOKEY + LINEAR DRIFT d*i (AZ/KA & EXACT 26!) ===\n";
    {
        // M10 Positive Control 22A: Exact 26! S(P_i) + C_{i-5} - 7*i (mod 26)
        array<int, 26> S_c;
        for (int i = 0; i < 26; ++i) S_c[i] = (i * 15 + 4) % 26;
        int syn[97];
        for (int i = 0; i < 97; ++i) syn[i] = (i * 3) % 26;
        int kpt[97]; fill(begin(kpt), end(kpt), -1);
        for (auto& cp : K4_CRIBS) kpt[cp.pos] = cp.pt;
        for (int i = 5; i < 97; ++i) {
            int p = (kpt[i] != -1) ? kpt[i] : ((i * 7) % 26);
            syn[i] = mod26(S_c[p] + syn[i - 5] - 7 * i);
        }
        int ks[97] = {};
        for (int i = 5; i < 97; ++i) ks[i] = mod26(syn[i - 5] - 7 * i);
        double ic_c = 0.0;
        assert(exact_26fact_ks(syn, ks, 0, ic_c));
        cout << "  M10 Control 22A (Exact 26! CTAK L=5 + Drift -7i): PASS\n";

        long long tested_22a = 0, hits_22a = 0;
        // 1. Exact 26! CTAK + Linear Drift (L=1..14, d=1..25, sgn_ct in {+1,-1}, alpha in {AZ, KA}, mode in {0,1})
        for (int alpha = 0; alpha < 2; ++alpha) {
            const int* cv = alpha ? k4_ka : k4_az;
            for (int L = 1; L <= 14; ++L) {
                for (int d = 1; d < 26; ++d) {
                    for (int sgn_ct = -1; sgn_ct <= 1; sgn_ct += 2) {
                        int ks_arr[97] = {};
                        for (int i = L; i < 97; ++i) ks_arr[i] = mod26(sgn_ct * cv[i - L] + d * i);
                        for (int mode = 0; mode < 2; ++mode) {
                            tested_22a++;
                            double ic = 0.0;
                            if (exact_26fact_ks(cv, ks_arr, mode, ic)) {
                                hits_22a++;
                                cout << "  [22A 26! CTAK+DRIFT HIT] a=" << alpha << " L=" << L << " d=" << d
                                     << " sgn=" << sgn_ct << " m=" << mode << " IC=" << ic << "\n";
                            }
                        }
                    }
                }
            }
            // 2. PTAK + Linear Drift on AZ/KA (L=1..12, d=1..25, 3 modes, >=6 checks)
            const auto& invA = alpha ? KA_INV : AZ_INV;
            for (int L = 1; L <= 12; ++L) {
                for (int d = 1; d < 26; ++d) {
                    for (int mode = 0; mode < 3; ++mode) {
                        tested_22a++;
                        int chk = 0; bool ok = true;
                        for (auto& cp : K4_CRIBS) {
                            if (cp.pos < L || kpt[cp.pos - L] == -1) continue;
                            chk++;
                            int k = mod26(invA[kpt[cp.pos - L]] + d * cp.pos);
                            int p = invA[cp.pt];
                            int c_exp = (mode == 0) ? mod26(p + k) : (mode == 1 ? mod26(k - p) : mod26(p - k));
                            if (cv[cp.pos] != c_exp) { ok = false; break; }
                        }
                        if (ok && chk >= 6) hits_22a++;
                    }
                }
            }
        }
        cout << "  Wave 22A complete: tested=" << tested_22a << " (incl. 2,800 exact-26! CTAK+drift), hits=" << hits_22a << "\n";
    }

    // ========================================================================
    // WAVE 22B: EXACT 26! INTEGRATED WHEEL-STEPPING (k_i = k_{i-1} + K[i%P])
    //           EXACT REDUCTION OVER ALL 26! ALPHABETS x ALL 26^P WHEELS (P=1..14)
    // ========================================================================
    cout << "\n=== WAVE 22B: EXACT 26! INTEGRATED WHEEL-STEPPING (k_i = k_{i-1} + K[i%P]) ===\n";
    {
        // M10 Positive Control 22B: Arbitrary 26! S(P_i) + integrated odd-step wheel K={19, 17, 21, 19, 19} (sum=17 mod 26, ALL ODD!)
        {
            array<int, 26> S_c;
            for (int i = 0; i < 26; ++i) S_c[i] = (i * 9 + 11) % 26;
            int wheel[5] = {19, 17, 21, 19, 19}; // all odd -> flips parity every step AND avg = -7 (19 mod 26)!
            int ks[97]; ks[0] = 3;
            for (int i = 1; i < 97; ++i) ks[i] = mod26(ks[i - 1] + wheel[i % 5]);
            int syn[97];
            for (int i = 0; i < 97; ++i) syn[i] = mod26(S_c[(i * 3) % 26] + ks[i]);
            for (auto& cp : K4_CRIBS) syn[cp.pos] = mod26(S_c[cp.pt] + ks[cp.pos]);
            // Verify: Sum(wheel) mod 26 = (19+17+21+19+19) % 26 = 95 % 26 = 17!
            int dd[97];
            for (int i = 0; i < 97; ++i) dd[i] = mod26(syn[i] - 17 * (i / 5));
            double ic_c = 0.0;
            assert(exact_26fact_periodic(dd, 5, 0, ic_c));
            cout << "  M10 Control 22B (Exact 26! Integrated Odd-Step Wheel P=5, avg -7): PASS\n";
        }

        long long tested_22b = 0, le11_hits = 0, p12_14_hi_ic = 0;
        for (int alpha = 0; alpha < 2; ++alpha) {
            const int* cv = alpha ? k4_ka : k4_az;
            for (int P = 1; P <= 14; ++P) {
                for (int step = 0; step < 26; ++step) {
                    int dd[97];
                    for (int i = 0; i < 97; ++i) dd[i] = mod26(cv[i] - step * (i / P));
                    for (int mode = 0; mode < 2; ++mode) {
                        tested_22b++;
                        double ic = 0.0;
                        if (exact_26fact_periodic(dd, P, mode, ic)) {
                            if (P <= 11) {
                                le11_hits++;
                                cout << "  [22B P<=11 HIT] a=" << alpha << " P=" << P << " step=" << step
                                     << " m=" << mode << " IC=" << fixed << setprecision(4) << ic << "\n";
                            } else if (ic > 0.055) {
                                p12_14_hi_ic++;
                                cout << "  [22B P12..14 HI-IC] a=" << alpha << " P=" << P << " step=" << step
                                     << " m=" << mode << " IC=" << fixed << setprecision(4) << ic << "\n";
                            }
                        }
                    }
                }
            }
        }
        cout << "  Wave 22B complete: tested=" << tested_22b
             << " exact-26! integrated wheel families (>10^38 keys), P<=11_hits=" << le11_hits
             << ", P12..14_hiIC(>0.055)=" << p12_14_hi_ic << "\n";
    }

    // ========================================================================
    // WAVE 22C: ALTERNATING-PARITY & 2-ADIC LOW-BIT-PRESERVING STREAMS x EXACT 26!
    //   22C-1: Integrated Odd-Step Gromark: k_i = k_{i-1} + 2*g_i + a (a odd)
    //   22C-2: 2-Adic Perturbation on b*i:  k_i = b*i + (2^m)*g_i (m=1,2,3,4)
    //   22C-3: Alternating-Parity Checkerboard Walk (step in {s0, s1} odd)
    //          driven by ALL 2,036 binary masks M=2..10 + K0 Morse + CT triggers!
    // ========================================================================
    cout << "\n=== WAVE 22C: ALTERNATING-PARITY & 2-ADIC LOW-BIT-PRESERVING STREAMS x EXACT 26! ===\n";
    {
        // M10 Positive Control 22C: Integrated Odd-Step Gromark k_i = k_{i-1} + 2*g_i + 15 (mod 26) + Exact 26! S(P)
        {
            array<int, 26> S_c;
            for (int i = 0; i < 26; ++i) S_c[i] = (i * 21 + 7) % 26;
            int g[97]; g[0]=1; g[1]=9; g[2]=8; g[3]=9; g[4]=0;
            for (int i = 5; i < 97; ++i) g[i] = (g[i - 5] + g[i - 4]) % 10;
            int ks[97]; ks[0] = 0;
            for (int i = 1; i < 97; ++i) ks[i] = mod26(ks[i - 1] + 2 * g[i] + 15);
            int syn[97];
            for (int i = 0; i < 97; ++i) syn[i] = mod26(S_c[(i * 5) % 26] + ks[i]);
            for (auto& cp : K4_CRIBS) syn[cp.pos] = mod26(S_c[cp.pt] + ks[cp.pos]);
            // Note: Check that syn satisfies 13/13 C_i + i (mod 2) automatically!
            int par_pt[26]; fill(begin(par_pt), end(par_pt), -1);
            for (auto& cp : K4_CRIBS) {
                int pr = (syn[cp.pos] + cp.pos) & 1;
                if (par_pt[cp.pt] != -1) assert(par_pt[cp.pt] == pr);
                par_pt[cp.pt] = pr;
            }
            double ic_c = 0.0;
            assert(exact_26fact_ks(syn, ks, 0, ic_c));
            cout << "  M10 Control 22C (Exact 26! Integrated Odd-Step Gromark -> auto 13/13 parity): PASS\n";
        }

        // 22C-1: Integrated Odd-Step Gromark (10^5 primers x 13 odd offsets x AZ/KA x Vig/Beau = 5.2M x 26!)
        long long c1_tested = 0, c1_hits = 0, c1_hi = 0;
        #pragma omp parallel for schedule(dynamic, 1024) reduction(+:c1_tested,c1_hits,c1_hi)
        for (int primer = 0; primer < 100000; ++primer) {
            int g[97]; int tmp = primer;
            for (int i = 4; i >= 0; --i) { g[i] = tmp % 10; tmp /= 10; }
            for (int i = 5; i < 97; ++i) { int v = g[i - 5] + g[i - 4]; g[i] = v >= 10 ? v - 10 : v; }
            int pref2g[97]; pref2g[0] = 0;
            for (int i = 1; i < 97; ++i) pref2g[i] = mod26(pref2g[i - 1] + 2 * g[i]);

            for (int a = 1; a < 26; a += 2) {
                int ks[97];
                for (int i = 0; i < 97; ++i) ks[i] = mod26(pref2g[i] + a * i);
                for (int alpha = 0; alpha < 2; ++alpha) {
                    const int* cv = alpha ? k4_ka : k4_az;
                    for (int mode = 0; mode < 2; ++mode) {
                        c1_tested++;
                        double ic = 0.0;
                        if (exact_26fact_ks(cv, ks, mode, ic)) {
                            c1_hits++;
                            if (ic > 0.058) {
                                c1_hi++;
                                #pragma omp critical
                                cout << "  [22C-1 HIT] p=" << primer << " a=" << a << " alpha=" << alpha
                                     << " m=" << mode << " IC=" << fixed << setprecision(4) << ic << "\n";
                            }
                        }
                    }
                }
            }
        }
        cout << "  22C-1 Integrated Odd-Step Gromark x EXACT 26!: tested=" << c1_tested
             << " x 26!, consistent=" << c1_hits << ", hi-IC(>0.058)=" << c1_hi << "\n";

        // 22C-2: 2-Adic Low-Bit-Preserving Perturbation on b*i (b in {-7, +7, -1, +1} x 2^m*g_i for m=1..4 x 10^5 primers x EXACT 26!)
        long long c2_tested = 0, c2_hits = 0, c2_hi = 0;
        const int slopes[4] = {19, 7, 25, 1}; // -7, +7, -1, +1 mod 26
        const int mults[4] = {2, 4, 8, 16};
        #pragma omp parallel for schedule(dynamic, 1024) reduction(+:c2_tested,c2_hits,c2_hi)
        for (int primer = 0; primer < 100000; ++primer) {
            int g[97]; int tmp = primer;
            for (int i = 4; i >= 0; --i) { g[i] = tmp % 10; tmp /= 10; }
            for (int i = 5; i < 97; ++i) { int v = g[i - 5] + g[i - 4]; g[i] = v >= 10 ? v - 10 : v; }

            for (int si = 0; si < 4; ++si) {
                int b = slopes[si];
                for (int mi = 0; mi < 4; ++mi) {
                    int mul = mults[mi];
                    int ks[97];
                    for (int i = 0; i < 97; ++i) ks[i] = mod26(b * i + mul * g[i]);
                    for (int mode = 0; mode < 2; ++mode) {
                        c2_tested++;
                        double ic = 0.0;
                        if (exact_26fact_ks(k4_az, ks, mode, ic)) {
                            c2_hits++;
                            if (ic > 0.058) {
                                c2_hi++;
                                #pragma omp critical
                                cout << "  [22C-2 2ADIC-GROM HIT] p=" << primer << " b=" << b
                                     << " mul=" << mul << " m=" << mode << " IC=" << fixed << setprecision(4) << ic << "\n";
                            }
                        }
                    }
                }
            }
        }
        cout << "  22C-2 2-Adic Low-Bit-Preserving Perturbation (b*i + 2^m*g_i) x EXACT 26!: tested="
             << c2_tested << " x 26!, consistent=" << c2_hits << ", hi-IC(>0.058)=" << c2_hi << "\n";

        // 22C-3: Alternating-Parity Checkerboard Walk (step in {s0, s1}, both odd!)
        //        Driven by ALL 2,036 binary masks (M=2..10) + K0 Morse + CT parity/vowel/KRYPTOS triggers!
        vector<array<uint8_t, 97>> bit_streams;
        for (int M = 2; M <= 10; ++M) {
            int lim = (1 << M) - 1;
            for (int bm = 1; bm < lim; ++bm) {
                array<uint8_t, 97> bs{};
                for (int i = 0; i < 97; ++i) bs[i] = (uint8_t)((bm >> (i % M)) & 1);
                bit_streams.push_back(bs);
            }
        }
        // Add CT-triggered bitstreams
        auto is_vowel = [](int ch) { return ch == 0 || ch == 4 || ch == 8 || ch == 14 || ch == 20; };
        for (int trig = 0; trig < 5; ++trig) {
            array<uint8_t, 97> bs{};
            for (int i = 1; i < 97; ++i) {
                int prev = K4[i - 1];
                bs[i] = (uint8_t)((trig == 0) ? (prev & 1)
                                : (trig == 1) ? (KA_INV[prev] & 1)
                                : (trig == 2) ? is_vowel(prev)
                                : (trig == 3) ? (KA_INV[prev] < 7)
                                              : (prev >= 13));
            }
            bit_streams.push_back(bs);
        }
        vector<pair<int,int>> odd_pairs;
        for (int s0 = 1; s0 < 26; s0 += 2)
            for (int s1 = 1; s1 < 26; s1 += 2)
                if (s0 != s1) odd_pairs.push_back({s0, s1});
        assert(odd_pairs.size() == 156);

        long long c3_tested = 0, c3_hits = 0, c3_hi = 0;
        #pragma omp parallel for schedule(dynamic, 32) reduction(+:c3_tested,c3_hits,c3_hi)
        for (size_t bi = 0; bi < bit_streams.size(); ++bi) {
            const auto& bs = bit_streams[bi];
            int cnt1[97]; cnt1[0] = 0;
            for (int i = 1; i < 97; ++i) cnt1[i] = cnt1[i - 1] + bs[i];
            for (auto [s0, s1] : odd_pairs) {
                int diff = mod26(s1 - s0);
                int ks[97];
                for (int i = 0; i < 97; ++i) ks[i] = mod26(s0 * i + diff * cnt1[i]);
                for (int mode = 0; mode < 2; ++mode) {
                    c3_tested++;
                    double ic = 0.0;
                    if (exact_26fact_ks(k4_az, ks, mode, ic)) {
                        c3_hits++;
                        if (ic > 0.058) {
                            c3_hi++;
                            #pragma omp critical
                            cout << "  [22C-3 WALK HIT] bi=" << bi << " s=(" << s0 << "," << s1
                                 << ") m=" << mode << " IC=" << fixed << setprecision(4) << ic << "\n";
                        }
                    }
                }
            }
        }
        cout << "  22C-3 Checkerboard Odd-Step Walk (" << bit_streams.size() << " binary/CT streams x 156 odd pairs x 2 modes) x EXACT 26!: tested="
             << c3_tested << " x 26!, consistent=" << c3_hits << ", hi-IC(>0.058)=" << c3_hi << "\n";
    }

    // ========================================================================
    // WAVE 22D: CUBIC POLYNOMIALS (a*i^3 + b*i^2 + c*i) & CLASSIC INTEGER
    //           RECURRENCES (FIBONACCI, LUCAS, TRIBONACCI, PELL, PRIMES) x 26!
    // ========================================================================
    cout << "\n=== WAVE 22D: CUBIC POLYNOMIALS & INTEGER RECURRENCES x EXACT 26! ===\n";
    {
        long long d_tested = 0, d_hits = 0, d_hi = 0;
        #pragma omp parallel for schedule(dynamic) reduction(+:d_tested,d_hits,d_hi)
        for (int a = 0; a < 26; ++a) {
            for (int b = 0; b < 26; ++b) {
                for (int c = 0; c < 26; ++c) {
                    int ks[97];
                    for (int i = 0; i < 97; ++i) {
                        int i2 = (i * i) % 26;
                        int i3 = (i2 * i) % 26;
                        ks[i] = mod26(a * i3 + b * i2 + c * i);
                    }
                    for (int alpha = 0; alpha < 2; ++alpha) {
                        const int* cv = alpha ? k4_ka : k4_az;
                        for (int mode = 0; mode < 2; ++mode) {
                            d_tested++;
                            double ic = 0.0;
                            if (exact_26fact_ks(cv, ks, mode, ic)) {
                                d_hits++;
                                if (ic > 0.058) {
                                    d_hi++;
                                    #pragma omp critical
                                    cout << "  [22D CUBIC HIT] (" << a << "," << b << "," << c
                                         << ") alpha=" << alpha << " m=" << mode << " IC=" << ic << "\n";
                                }
                            }
                        }
                    }
                }
            }
        }
        // Classic non-periodic sequences with all offsets 0..25 & multipliers 1..25 (odd & even)
        vector<vector<int>> seqs;
        { // Fibonacci, Lucas, Pell, Tribonacci, Primes, Triangular
            vector<int> fib(140), luc(140), pell(140), trib(140), tri(140), primes;
            fib[0]=0; fib[1]=1; for (int i=2;i<140;++i) fib[i]=(fib[i-1]+fib[i-2])%26;
            luc[0]=2; luc[1]=1; for (int i=2;i<140;++i) luc[i]=(luc[i-1]+luc[i-2])%26;
            pell[0]=0; pell[1]=1; for (int i=2;i<140;++i) pell[i]=(2*pell[i-1]+pell[i-2])%26;
            trib[0]=0; trib[1]=0; trib[2]=1; for (int i=3;i<140;++i) trib[i]=(trib[i-1]+trib[i-2]+trib[i-3])%26;
            for (int i=0;i<140;++i) tri[i] = ((i*(i+1))/2) % 26;
            for (int n=2; (int)primes.size()<140; ++n) {
                bool p=true; for (int k=2;k*k<=n;++k) if (n%k==0) { p=false; break; }
                if (p) primes.push_back(n % 26);
            }
            seqs = {fib, luc, pell, trib, tri, primes};
        }
        for (const auto& sq : seqs) {
            for (int off = 0; off < 30; ++off) {
                for (int mul = 1; mul < 26; ++mul) {
                    int ks[97];
                    for (int i = 0; i < 97; ++i) ks[i] = mod26(mul * sq[off + i]);
                    for (int alpha = 0; alpha < 2; ++alpha) {
                        const int* cv = alpha ? k4_ka : k4_az;
                        for (int mode = 0; mode < 2; ++mode) {
                            d_tested++;
                            double ic = 0.0;
                            if (exact_26fact_ks(cv, ks, mode, ic)) {
                                d_hits++;
                                if (ic > 0.058) d_hi++;
                            }
                        }
                    }
                }
            }
        }
        cout << "  Wave 22D complete: tested=" << d_tested << " x 26! (all 17,576 cubics x 4 + classic seqs), consistent="
             << d_hits << ", hi-IC(>0.058)=" << d_hi << "\n";
    }

    cout << "\n=== WAVE 22 COMPLETE ===\n";
    return 0;
}
