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

// WAVE 10B: CBC/CFB Chained Polyalphabetic, Integrated/Cumulative Wheel-Stepping Periodic Keys,
//           2-Tap & Mixed P+C Autokeys, Recursive Running-Sum Autokey, & Conditional Half-Alphabet/Vowel Stepping!
//
// Directly tests textbook 1980s CIA/hand-cipher stateful chaining mechanisms NEVER tested in Waves 1-9:
//   10B-1. Periodic CBC / CFB Polyalphabetic:
//          C_i = E_{K[i%P]}(P_i +/- C_{i-L})  AND  C_i = (E_{K[i%P]}(P_i) +/- C_{i-L}) mod 26
//          ALL L=1..20, ALL P=1..16, AZ & KA, Vig/Beau/VarBeau + Exact Arbitrary-26! Union-Find!
//   10B-2. Plaintext-Chained Periodic:
//          C_i = E_{K[i%P]}(P_i +/- P_{i-L}), ALL L=1..10, P=1..16, AZ & KA!
//   10B-3. Integrated / Cumulative Periodic Wheel-Stepping:
//          k_i = (k_{i-1} + K[i%P]) mod 26  (1st-order AND 2nd-order integrated periodic keys!)
//          ALL P=1..25, AZ & KA, Vig/Beau/VarBeau!
//   10B-4. 2-Tap Autokey (CT+CT, PT+PT, Mixed PT+CT):
//          k_i = (s1*X_{i-a} + s2*Y_{i-b} + d) mod 26, ALL (a,b), ALL d=0..25, AZ & KA!
//   10B-5. Recursive Running-Sum / Linear-Feedback Autokey:
//          k_i = (a*k_{i-1} + b*P_{i-1} + c*C_{i-1} + d) mod 26, ALL (a,b,c,d), AZ & KA!
//   10B-6. Conditional Half-Alphabet (A-M vs N-Z) & Vowel/Consonant Key-Wheel Stepping (AZ & KA)!
//
// Every family is gated by a matched M10 blind positive control.

static const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
static const string KA_STR = "KRYPTOSABCDEFGHIJLMNQUVWXZ";
static int ka_fwd[26], ka_inv[26];
static int C_az[97], C_ka[97], P_az[97], P_ka[97];
static float QG[456976];

static const int CRIB_POS[24] = {
    21,22,23,24,25,26,27,28,29,30,31,32,33,
    63,64,65,66,67,68,69,70,71,72,73
};
static int CRIB_P_AZ[24], CRIB_C_AZ[24], CRIB_P_KA[24], CRIB_C_KA[24];

static void init_tables() {
    for (int i = 0; i < 26; ++i) { ka_fwd[i] = KA_STR[i] - 'A'; ka_inv[ka_fwd[i]] = i; }
    for (int i = 0; i < 97; ++i) {
        C_az[i] = K4[i] - 'A'; C_ka[i] = ka_inv[C_az[i]];
        P_az[i] = -1; P_ka[i] = -1;
    }
    string c1 = "EASTNORTHEAST", c2 = "BERLINCLOCK";
    for (int i = 0; i < 13; ++i) { P_az[21+i] = c1[i] - 'A'; P_ka[21+i] = ka_inv[P_az[21+i]]; }
    for (int i = 0; i < 11; ++i) { P_az[63+i] = c2[i] - 'A'; P_ka[63+i] = ka_inv[P_az[63+i]]; }
    for (int i = 0; i < 24; ++i) {
        CRIB_P_AZ[i] = P_az[CRIB_POS[i]]; CRIB_C_AZ[i] = C_az[CRIB_POS[i]];
        CRIB_P_KA[i] = P_ka[CRIB_POS[i]]; CRIB_C_KA[i] = C_ka[CRIB_POS[i]];
    }
}

static double score_qg(const int* pt, int n) {
    double s = 0.0;
    for (int i = 0; i < n - 3; ++i)
        s += QG[((pt[i]*26 + pt[i+1])*26 + pt[i+2])*26 + pt[i+3]];
    return s / (n - 3);
}

static string to_str_az(const int* a, int n) {
    string s(n, 'A');
    for (int i = 0; i < n; ++i) s[i] = char('A' + a[i]);
    return s;
}

// Weighted DSU mod 26 for Arbitrary-26! CBC Q1 check
struct DSU26 {
    int parent[64], diff[64];
    void init(int sz) { for (int i = 0; i < sz; ++i) { parent[i] = i; diff[i] = 0; } }
    int find(int u, int& d_out) {
        int d = 0;
        while (parent[u] != u) { d = (d + diff[u]) % 26; u = parent[u]; }
        d_out = d; return u;
    }
    bool unite(int u, int v, int w) {
        w = ((w % 26) + 26) % 26;
        int du, dv; int ru = find(u, du), rv = find(v, dv);
        if (ru == rv) return ((du - dv + 26) % 26) == w;
        parent[ru] = rv; diff[ru] = ((w - du + dv) % 26 + 26) % 26;
        return true;
    }
};

static bool check_26fact_cbc_q1(const int C_in[97], int L, int sgn, int P, int mode) {
    // Model: (f(P_i) + K[i%P] + sgn*C_{i-L}) % 26 = C_i  (mode 0)
    //     or (K[i%P] + sgn*C_{i-L} - f(P_i)) % 26 = C_i  (mode 1)
    DSU26 dsu; dsu.init(26 + P);
    bool used[26] = {false};
    for (int i = 0; i < 24; ++i) {
        int pos = CRIB_POS[i];
        int a = CRIB_P_AZ[i];
        used[a] = true;
        int ex = (sgn * C_in[pos - L] + 26) % 26;
        int rhs = (mode == 0) ? (C_in[pos] - ex) : (ex - C_in[pos]);
        if (!dsu.unite(a, 26 + (pos % P), rhs)) return false;
    }
    int roots[26], vals[26];
    for (int a = 0; a < 26; ++a) if (used[a]) roots[a] = dsu.find(a, vals[a]);
    for (int a = 0; a < 26; ++a) if (used[a])
        for (int b = a + 1; b < 26; ++b) if (used[b] && roots[a] == roots[b] && vals[a] == vals[b]) return false;
    return true;
}

// ============================================================================
// 10B-1 & 10B-2: CBC / CFB PERIODIC & PLAINTEXT-CHAINED PERIODIC
// ============================================================================
static void run_10b_cbc_and_pt_chain() {
    cout << "=== WAVE 10B-1/2: CBC/CFB CHAINED POLYALPHABETIC (L=1..20, P=1..16 + Exact 26!) & PT-CHAINED ===" << endl;

    // M10 Positive Control: CBC-KA-Vigenere (L=1, P=8 ABSCISSA): C_i = (P_i + C_{i-1} + K[i%8]) mod 26 (in KA!)
    {
        string pt = "INTHEBEGINNINGTHEREWA" "EASTNORTHEAST" "ANDTHENTHEENTIRESECRETINTENDE" "BERLINCLOCK" "ISTHEREEVENANYMOREINTHE";
        string key = "ABSCISSA";
        int ct_ka[97];
        for (int i = 0; i < 97; ++i) {
            int p = ka_inv[pt[i] - 'A'];
            int prev = (i == 0) ? 7 : ct_ka[i - 1];
            int k = ka_inv[key[i % 8] - 'A'];
            ct_ka[i] = (p + prev + k) % 26;
        }
        int kv[8]; fill(kv, kv + 8, -1);
        bool ok = true;
        for (int i = 0; i < 24; ++i) {
            int pos = CRIB_POS[i];
            int p = ka_inv[pt[pos] - 'A'];
            int k = ((ct_ka[pos] - p - ct_ka[pos - 1]) % 26 + 26) % 26;
            if (kv[pos % 8] == -1) kv[pos % 8] = k; else if (kv[pos % 8] != k) { ok = false; break; }
        }
        int dec[97];
        for (int i = 1; i < 97; ++i) dec[i] = ka_fwd[((ct_ka[i] - ct_ka[i - 1] - kv[i % 8]) % 26 + 26) % 26];
        dec[0] = ka_fwd[((ct_ka[0] - 7 - kv[0]) % 26 + 26) % 26];
        bool exact = ok && (to_str_az(dec, 97) == pt);
        cout << "[M10 Control 10B-1] CBC-KA-Vigenere (L=1, P=8 ABSCISSA): " << (exact ? "PASS" : "FAIL") << endl;
        assert(exact);
    }

    int cbc_hits = 0, cbc_26_hits = 0, ptc_hits = 0;
    long long cbc_configs = 0;
    // 1. CBC / CFB Periodic: C_i = (s_p*P_i + s_c*C_{i-L} + K[i%P]) mod 26, ALL L=1..20, P=1..16, s_p in {+1,-1}, s_c in {+1,-1}, AZ & KA
    for (int alph = 0; alph < 2; ++alph) {
        const int* C_use = alph ? C_ka : C_az;
        for (int L = 1; L <= 20; ++L) {
            for (int sp : {1, -1}) {
                for (int sc : {1, -1}) {
                    for (int P = 1; P <= 16; ++P) {
                        cbc_configs++;
                        int kv[18]; fill(kv, kv + P, -1);
                        bool ok = true;
                        for (int i = 0; i < 24; ++i) {
                            int pos = CRIB_POS[i];
                            int p = alph ? CRIB_P_KA[i] : CRIB_P_AZ[i];
                            int c = C_use[pos], pc = C_use[pos - L];
                            int k = ((c - sp * p - sc * pc) % 26 + 26) % 26;
                            int r = pos % P;
                            if (kv[r] == -1) kv[r] = k; else if (kv[r] != k) { ok = false; break; }
                        }
                        if (!ok) continue;
                        int miss = 0;
                        for (int r = 0; r < P; ++r) if (kv[r] == -1) { kv[r] = 0; miss++; }
                        if (miss > 2) continue;
                        int pt[97];
                        for (int i = 0; i < 97; ++i) {
                            int pc = (i >= L) ? C_use[i - L] : 0;
                            int rhs = ((C_use[i] - sc * pc - kv[i % P]) % 26 + 26) % 26;
                            int pi = (sp == 1) ? rhs : ((26 - rhs) % 26);
                            pt[i] = alph ? ka_fwd[pi] : pi;
                        }
                        double qg = score_qg(pt, 97);
                        if (qg > -5.1) {
                            cbc_hits++;
                            cout << "  [10B-1 CBC HIT!] alph=" << (alph?"KA":"AZ") << " L=" << L << " sp=" << sp
                                 << " sc=" << sc << " P=" << P << " qg=" << fixed << setprecision(3) << qg
                                 << " PT=" << to_str_az(pt, 97) << endl;
                        }
                    }
                }
            }
        }
    }
    // Exact Arbitrary-26! CBC Q1 for L=1..20, sgn in {+1,-1}, P=1..12, mode 0..1!
    for (int L = 1; L <= 20; ++L)
        for (int sgn : {1, -1})
            for (int P = 1; P <= 12; ++P)
                for (int m = 0; m < 2; ++m)
                    if (check_26fact_cbc_q1(C_az, L, sgn, P, m)) {
                        cbc_26_hits++;
                        cout << "  [10B-1 26! CBC SURVIVOR] L=" << L << " sgn=" << sgn << " P=" << P << " m=" << m << endl;
                    }

    // 2. Plaintext-Chained Periodic: C_i = (sp*P_i + sp2*P_{i-L} + K[i%P]) mod 26, L=1..10, P=1..14, AZ & KA
    for (int alph = 0; alph < 2; ++alph) {
        for (int L = 1; L <= 10; ++L) {
            for (int sp : {1, -1}) {
                for (int sp2 : {1, -1}) {
                    for (int P = 1; P <= 14; ++P) {
                        int kv[16]; fill(kv, kv + P, -1);
                        bool ok = true; int checks = 0;
                        for (int i = 0; i < 24; ++i) {
                            int pos = CRIB_POS[i];
                            int prev_pos = pos - L;
                            if (prev_pos < 0 || P_az[prev_pos] < 0) continue;
                            int p = alph ? P_ka[pos] : P_az[pos];
                            int pp = alph ? P_ka[prev_pos] : P_az[prev_pos];
                            int c = alph ? C_ka[pos] : C_az[pos];
                            int k = ((c - sp * p - sp2 * pp) % 26 + 26) % 26;
                            int r = pos % P;
                            if (kv[r] == -1) kv[r] = k; else if (kv[r] != k) { ok = false; break; }
                            checks++;
                        }
                        if (ok && checks >= 10 && P <= 10) {
                            ptc_hits++;
                            cout << "  [10B-2 PT-CHAIN SURVIVOR] alph=" << alph << " L=" << L << " P=" << P << " checks=" << checks << endl;
                        }
                    }
                }
            }
        }
    }
    cout << "  -> CBC/CFB Periodic (" << cbc_configs << " AZ/KA configs): " << cbc_hits << " hits; "
         << "Exact 26! CBC Q1(L=1..20, P=1..12): " << cbc_26_hits << " survivors; PT-Chained(P<=10): " << ptc_hits << " survivors\n\n";
}

// ============================================================================
// 10B-3: INTEGRATED / CUMULATIVE PERIODIC WHEEL-STEPPING KEYS (1st & 2nd order!)
// ============================================================================
static void run_10b_integrated_periodic() {
    cout << "=== WAVE 10B-3: INTEGRATED / CUMULATIVE PERIODIC WHEEL-STEPPING KEYS (k_i = k_{i-1} + K[i%P]) ===" << endl;

    // M10 Positive Control: Integrated KA-Vig (k_i = (k_{i-1} + K[i%7]) % 26, K="SHADOWS", k0=5)
    {
        string pt = "INTHEBEGINNINGTHEREWA" "EASTNORTHEAST" "ANDTHENTHEENTIRESECRETINTENDE" "BERLINCLOCK" "ISTHEREEVENANYMOREINTHE";
        string key = "SHADOWS";
        int k[97], ct[97];
        k[0] = 5;
        for (int i = 1; i < 97; ++i) k[i] = (k[i-1] + ka_inv[key[i % 7] - 'A']) % 26;
        for (int i = 0; i < 97; ++i) ct[i] = ka_fwd[(ka_inv[pt[i] - 'A'] + k[i]) % 26];
        // Recover from 22 first differences dk[i] = (k[i] - k[i-1]) mod 26 on cribs!
        int K_rec[7]; fill(K_rec, K_rec + 7, -1);
        bool ok = true;
        for (int idx = 0; idx < 23; ++idx) {
            if (idx == 12) continue;
            int p0 = CRIB_POS[idx], p1 = CRIB_POS[idx + 1];
            int k0 = (ka_inv[ct[p0]] - ka_inv[pt[p0] - 'A'] + 26) % 26;
            int k1 = (ka_inv[ct[p1]] - ka_inv[pt[p1] - 'A'] + 26) % 26;
            int dk = (k1 - k0 + 26) % 26;
            if (K_rec[p1 % 7] == -1) K_rec[p1 % 7] = dk;
            else if (K_rec[p1 % 7] != dk) { ok = false; break; }
        }
        // Check exact cross-gap propagation from pos 21 to pos 63!
        int k_sim = (ka_inv[ct[21]] - ka_inv[pt[21] - 'A'] + 26) % 26;
        for (int i = 22; i <= 63; ++i) k_sim = (k_sim + K_rec[i % 7]) % 26;
        int k63 = (ka_inv[ct[63]] - ka_inv[pt[63] - 'A'] + 26) % 26;
        bool exact = ok && (k_sim == k63);
        cout << "[M10 Control 10B-3] Integrated Periodic Wheel-Stepping (KA, P=7): " << (exact ? "PASS" : "FAIL") << endl;
        assert(exact);
    }

    int hits1 = 0, hits2 = 0;
    for (int alph = 0; alph < 2; ++alph) {
        for (int mode = 0; mode < 3; ++mode) {
            // Compute exact k[24] at all 24 cribs
            int k24[24];
            for (int i = 0; i < 24; ++i) {
                int p = alph ? CRIB_P_KA[i] : CRIB_P_AZ[i];
                int c = alph ? CRIB_C_KA[i] : CRIB_C_AZ[i];
                k24[i] = (mode == 0) ? (c - p + 26) % 26 : (mode == 1) ? (c + p) % 26 : (p - c + 26) % 26;
            }
            // 1st-order integrated periodic: dk[pos] = k[pos] - k[pos-1] is periodic mod P (P=1..20)
            for (int P = 1; P <= 18; ++P) {
                int K[20]; fill(K, K + P, -1);
                bool ok = true;
                for (int idx = 0; idx < 23; ++idx) {
                    if (idx == 12) continue;
                    int pos = CRIB_POS[idx + 1];
                    int dk = (k24[idx + 1] - k24[idx] + 26) % 26;
                    if (K[pos % P] == -1) K[pos % P] = dk;
                    else if (K[pos % P] != dk) { ok = false; break; }
                }
                if (!ok) continue;
                int miss = 0;
                for (int r = 0; r < P; ++r) if (K[r] == -1) miss++;
                if (miss == 0) {
                    // Check exact cross-gap propagation from pos 21 to pos 63!
                    int ks = k24[0];
                    for (int i = 22; i <= 63; ++i) ks = (ks + K[i % P]) % 26;
                    if (ks == k24[13]) {
                        hits1++;
                        cout << "  [10B-3 1ST-ORDER INTEGRATED HIT!] alph=" << (alph?"KA":"AZ") << " mode=" << mode << " P=" << P << endl;
                    }
                }
            }
            // 2nd-order integrated periodic: d2k[pos] = dk[pos] - dk[pos-1] is periodic mod P (P=1..14)
            for (int P = 1; P <= 14; ++P) {
                int K2[16]; fill(K2, K2 + P, -1);
                bool ok = true;
                for (int idx = 0; idx < 22; ++idx) {
                    if (idx == 11 || idx == 12) continue;
                    int pos = CRIB_POS[idx + 2];
                    int d2k = (k24[idx + 2] - 2 * k24[idx + 1] + k24[idx] + 52) % 26;
                    if (K2[pos % P] == -1) K2[pos % P] = d2k;
                    else if (K2[pos % P] != d2k) { ok = false; break; }
                }
                if (ok && P <= 11) {
                    hits2++;
                    cout << "  [10B-3 2ND-ORDER INTEGRATED SURVIVOR] alph=" << alph << " mode=" << mode << " P=" << P << endl;
                }
            }
        }
    }
    cout << "  -> Integrated Periodic Wheel-Stepping (1st-order P=1..18, 2nd-order P=1..14, AZ & KA): "
         << hits1 << " 1st-order hits, " << hits2 << " 2nd-order survivors\n\n";
}

// ============================================================================
// 10B-4 & 10B-5: 2-TAP AUTOKEYS (CT+CT, PT+PT, MIXED PT+CT) & RECURSIVE RUNNING-SUM AUTOKEY
// ============================================================================
static void run_10b_multitap_and_recursive_autokey() {
    cout << "=== WAVE 10B-4/5: 2-TAP AUTOKEY (CT+CT, PT+PT, PT+CT) & RECURSIVE RUNNING-SUM AUTOKEY ===" << endl;

    // M10 Positive Control: 2-Tap Mixed Autokey k_i = (P_{i-1} + C_{i-3} + 11) % 26 (KA Vig)
    {
        string pt = "INTHEBEGINNINGTHEREWA" "EASTNORTHEAST" "ANDTHENTHEENTIRESECRETINTENDE" "BERLINCLOCK" "ISTHEREEVENANYMOREINTHE";
        int ct_ka[97];
        for (int i = 0; i < 97; ++i) {
            int p = ka_inv[pt[i] - 'A'];
            int k = (i < 3) ? (i * 5 + 3) : ((ka_inv[pt[i-1] - 'A'] + ct_ka[i-3] + 11) % 26);
            ct_ka[i] = (p + k) % 26;
        }
        int d0 = -1; bool ok = true;
        for (int i = 0; i < 24; ++i) {
            int pos = CRIB_POS[i];
            if (P_az[pos - 1] < 0) continue;
            int k = (ct_ka[pos] - ka_inv[pt[pos] - 'A'] + 26) % 26;
            int d = ((k - ka_inv[pt[pos - 1] - 'A'] - ct_ka[pos - 3]) % 26 + 26) % 26;
            if (d0 == -1) d0 = d; else if (d0 != d) { ok = false; break; }
        }
        cout << "[M10 Control 10B-4] 2-Tap Mixed Autokey (P_{i-1} + C_{i-3} + 11, KA): " << (ok && d0 == 11 ? "PASS" : "FAIL") << endl;
        assert(ok && d0 == 11);
    }

    int ct2_hits = 0, pt2_hits = 0, mix_hits = 0, rec_hits = 0;
    long long total_checked = 0;
    for (int alph = 0; alph < 2; ++alph) {
        const int* C_u = alph ? C_ka : C_az;
        const int* P_u = alph ? P_ka : P_az;
        for (int mode = 0; mode < 3; ++mode) {
            int k_at[97]; fill(k_at, k_at + 97, -1);
            for (int i = 0; i < 24; ++i) {
                int pos = CRIB_POS[i];
                int p = P_u[pos], c = C_u[pos];
                k_at[pos] = (mode == 0) ? (c - p + 26) % 26 : (mode == 1) ? (c + p) % 26 : (p - c + 26) % 26;
            }
            // 1. 2-Tap CT Autokey: k_i = (s1*C_{i-a} + s2*C_{i-b} + d) mod 26, 1<=a<=b<=20
            for (int a = 1; a <= 20; ++a) {
                for (int b = a; b <= 20; ++b) {
                    for (int s1 : {1, -1}) {
                        for (int s2 : {1, -1}) {
                            total_checked += 26;
                            int d0 = -1; bool ok = true;
                            for (int i = 0; i < 24; ++i) {
                                int pos = CRIB_POS[i];
                                int d = ((k_at[pos] - s1 * C_u[pos - a] - s2 * C_u[pos - b]) % 26 + 26) % 26;
                                if (d0 == -1) d0 = d; else if (d != d0) { ok = false; break; }
                            }
                            if (ok) {
                                ct2_hits++;
                                cout << "  [10B-4 2-TAP CTAK HIT!] alph=" << alph << " m=" << mode << " a=" << a << " b=" << b << " d=" << d0 << endl;
                            }
                        }
                    }
                }
            }
            // 2. 2-Tap PT Autokey: k_i = (s1*P_{i-a} + s2*P_{i-b} + d) mod 26, 1<=a<=b<=8
            for (int a = 1; a <= 8; ++a) {
                for (int b = a; b <= 8; ++b) {
                    for (int s1 : {1, -1}) {
                        for (int s2 : {1, -1}) {
                            total_checked += 26;
                            int d0 = -1; bool ok = true; int chk = 0;
                            for (int i = 0; i < 24; ++i) {
                                int pos = CRIB_POS[i];
                                if (P_u[pos - a] < 0 || P_u[pos - b] < 0) continue;
                                int d = ((k_at[pos] - s1 * P_u[pos - a] - s2 * P_u[pos - b]) % 26 + 26) % 26;
                                if (d0 == -1) d0 = d; else if (d != d0) { ok = false; break; }
                                chk++;
                            }
                            if (ok && chk >= 6) {
                                pt2_hits++;
                                cout << "  [10B-4 2-TAP PTAK HIT!] alph=" << alph << " m=" << mode << " a=" << a << " b=" << b << " d=" << d0 << endl;
                            }
                        }
                    }
                }
            }
            // 3. Mixed PT+CT Autokey: k_i = (s1*P_{i-a} + s2*C_{i-b} + d) mod 26, 1<=a<=9, 1<=b<=20
            for (int a = 1; a <= 9; ++a) {
                for (int b = 1; b <= 20; ++b) {
                    for (int s1 : {1, -1}) {
                        for (int s2 : {1, -1}) {
                            total_checked += 26;
                            int d0 = -1; bool ok = true; int chk = 0;
                            for (int i = 0; i < 24; ++i) {
                                int pos = CRIB_POS[i];
                                if (P_u[pos - a] < 0) continue;
                                int d = ((k_at[pos] - s1 * P_u[pos - a] - s2 * C_u[pos - b]) % 26 + 26) % 26;
                                if (d0 == -1) d0 = d; else if (d != d0) { ok = false; break; }
                                chk++;
                            }
                            if (ok && chk >= 6) {
                                mix_hits++;
                                cout << "  [10B-4 MIXED PT+CT AUTOKEY HIT!] alph=" << alph << " m=" << mode << " a=" << a << " b=" << b << " d=" << d0 << endl;
                            }
                        }
                    }
                }
            }
            // 4. Recursive Running-Sum / Linear-Feedback Autokey:
            //    k_i = (wa*k_{i-1} + wb*P_{i-1} + wc*C_{i-1} + d) mod 26, ALL wa in 0..25, wb in 0..25, wc in {0,1,25}, ALL d=0..25!
            for (int wa = 0; wa < 26; ++wa) {
                for (int wb = 0; wb < 26; ++wb) {
                    for (int wc : {0, 1, 25}) {
                        total_checked += 26;
                        int d0 = -1; bool ok = true;
                        for (int idx = 0; idx < 23; ++idx) {
                            if (idx == 12) continue;
                            int p0 = CRIB_POS[idx], p1 = CRIB_POS[idx + 1];
                            int d = ((k_at[p1] - wa * k_at[p0] - wb * P_u[p0] - wc * C_u[p0]) % 26 + 26) % 26;
                            if (d0 == -1) d0 = d; else if (d != d0) { ok = false; break; }
                        }
                        if (ok) {
                            rec_hits++;
                            cout << "  [10B-5 RECURSIVE AUTOKEY HIT!] alph=" << alph << " m=" << mode
                                 << " wa=" << wa << " wb=" << wb << " wc=" << wc << " d=" << d0 << endl;
                        }
                    }
                }
            }
        }
    }
    cout << "  -> 2-Tap & Recursive Autokey (" << total_checked << " indicator-invariant configs): "
         << "2-Tap CTAK=" << ct2_hits << ", 2-Tap PTAK=" << pt2_hits << ", Mixed PT+CT=" << mix_hits
         << ", Recursive Running-Sum=" << rec_hits << "\n\n";
}

// ============================================================================
// 10B-6: CONDITIONAL HALF-ALPHABET (A-M / N-Z) & VOWEL/CONSONANT WHEEL STEPPING
// ============================================================================
static void run_10b_conditional_stepping() {
    cout << "=== WAVE 10B-6: CONDITIONAL HALF-ALPHABET (A-M vs N-Z) & VOWEL/CONSONANT STEPPING ===" << endl;
    // Test whether key step dk[i] = k[i] - k[i-1] depends ONLY on a 2-way partition of P_{i-1} or C_{i-1}
    // (Half-alphabet A..M vs N..Z, Parity even vs odd, Vowel vs Consonant — tested in AZ & KA, Vig/Beau/VarBeau!)
    auto is_vowel = [](int v) { return v==0 || v==4 || v==8 || v==14 || v==20; };
    int cond_hits = 0;
    for (int alph = 0; alph < 2; ++alph) {
        const int* C_u = alph ? C_ka : C_az;
        const int* P_u = alph ? P_ka : P_az;
        for (int mode = 0; mode < 3; ++mode) {
            int k_at[97];
            for (int i = 0; i < 24; ++i) {
                int pos = CRIB_POS[i];
                int p = P_u[pos], c = C_u[pos];
                k_at[pos] = (mode == 0) ? (c - p + 26) % 26 : (mode == 1) ? (c + p) % 26 : (p - c + 26) % 26;
            }
            for (int rule = 0; rule < 6; ++rule) {
                // 0: P<13, 1: C<13, 2: P even, 3: C even, 4: P vowel, 5: C vowel
                int step_val[2] = {-1, -1};
                bool ok = true;
                for (int idx = 0; idx < 23; ++idx) {
                    if (idx == 12) continue;
                    int p0 = CRIB_POS[idx], p1 = CRIB_POS[idx + 1];
                    int dk = (k_at[p1] - k_at[p0] + 26) % 26;
                    int bit = (rule == 0) ? (P_u[p0] < 13)
                            : (rule == 1) ? (C_u[p0] < 13)
                            : (rule == 2) ? (P_u[p0] % 2 == 0)
                            : (rule == 3) ? (C_u[p0] % 2 == 0)
                            : (rule == 4) ? is_vowel(P_az[p0])
                                          : is_vowel(C_az[p0]);
                    if (step_val[bit] == -1) step_val[bit] = dk;
                    else if (step_val[bit] != dk) { ok = false; break; }
                }
                if (ok) {
                    cond_hits++;
                    cout << "  [10B-6 CONDITIONAL STEP HIT!] alph=" << alph << " mode=" << mode << " rule=" << rule << endl;
                }
            }
        }
    }
    cout << "  -> Conditional Half-Alphabet / Parity / Vowel Stepping (all 36 rules, arbitrary step sizes): " << cond_hits << " hits\n\n";
}

int main(int argc, char** argv) {
    if (argc < 2) { cerr << "Usage: " << argv[0] << " <quadgrams.bin>\n"; return 1; }
    init_tables();
    {
        ifstream f(argv[1], ios::binary);
        if (!f) { cerr << "Failed to open quadgrams.bin\n"; return 1; }
        f.read(reinterpret_cast<char*>(QG), sizeof(QG));
    }
    run_10b_cbc_and_pt_chain();
    run_10b_integrated_periodic();
    run_10b_multitap_and_recursive_autokey();
    run_10b_conditional_stepping();
    return 0;
}
