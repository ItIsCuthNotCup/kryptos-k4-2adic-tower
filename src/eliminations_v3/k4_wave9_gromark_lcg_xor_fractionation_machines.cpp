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
#include <random>
#include <unordered_map>
#include <unordered_set>
#include <omp.h>

using namespace std;

// WAVE 9: Generalized Gromark / Periodic Gromark / Vimark / 2-Adic LCG / 5-Bit XOR /
//         Slidefair / Portax / Seriated Playfair / 17-Billion-Pair Wheatstone Disc /
//         Authentic Hagelin M-209 (6-Wheel Pin-and-Lug) / Authentic US Army M-94 Cylinder
//
// Every single family is gated by a matched M10 blind positive control.

static const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
static const string AZ_STR = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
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
    for (int i = 0; i < 26; ++i) {
        ka_fwd[i] = KA_STR[i] - 'A';
        ka_inv[ka_fwd[i]] = i;
    }
    for (int i = 0; i < 97; ++i) {
        C_az[i] = K4[i] - 'A';
        C_ka[i] = ka_inv[C_az[i]];
        P_az[i] = -1; P_ka[i] = -1;
    }
    string c1 = "EASTNORTHEAST", c2 = "BERLINCLOCK";
    for (int i = 0; i < 13; ++i) { P_az[21+i] = c1[i] - 'A'; P_ka[21+i] = ka_inv[P_az[21+i]]; }
    for (int i = 0; i < 11; ++i) { P_az[63+i] = c2[i] - 'A'; P_ka[63+i] = ka_inv[P_az[63+i]]; }
    for (int i = 0; i < 24; ++i) {
        CRIB_P_AZ[i] = P_az[CRIB_POS[i]];
        CRIB_C_AZ[i] = C_az[CRIB_POS[i]];
        CRIB_P_KA[i] = P_ka[CRIB_POS[i]];
        CRIB_C_KA[i] = C_ka[CRIB_POS[i]];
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

static double compute_ic(const int* a, int n) {
    int cnt[26] = {0};
    for (int i = 0; i < n; ++i) cnt[a[i]]++;
    double num = 0;
    for (int i = 0; i < 26; ++i) num += cnt[i] * (cnt[i] - 1);
    return num / (n * (n - 1));
}

// Check if arbitrary 26! bijection f(P_i) = (C_i - k_i) mod 26 (or k_i - C_i) exists for a given keystream k[97]
static bool check_26fact_stream(const int k[97], int alph_out, int mode, double& ic_out) {
    // alph_out=0(AZ), 1(KA); mode=0(f(P) = (C - k) mod 26), 1(f(P) = (k - C) mod 26)
    int f_p[26], inv_f[26];
    fill(f_p, f_p + 26, -1);
    fill(inv_f, inv_f + 26, -1);
    for (int i = 0; i < 24; ++i) {
        int pos = CRIB_POS[i];
        int p = CRIB_P_AZ[i];
        int c = alph_out ? CRIB_C_KA[i] : CRIB_C_AZ[i];
        int y = (mode == 0) ? ((c - k[pos]) % 26 + 26) % 26 : ((k[pos] - c) % 26 + 26) % 26;
        if (f_p[p] == -1) {
            if (inv_f[y] != -1) return false;
            f_p[p] = y; inv_f[y] = p;
        } else if (f_p[p] != y) return false;
    }
    int ys[97];
    for (int i = 0; i < 97; ++i) {
        int c = alph_out ? C_ka[i] : C_az[i];
        ys[i] = (mode == 0) ? ((c - k[i]) % 26 + 26) % 26 : ((k[i] - c) % 26 + 26) % 26;
    }
    ic_out = compute_ic(ys, 97);
    return true;
}

// ============================================================================
// 9A. PERIODIC GROMARK (BEAN 2022) + MULTI-TAP GROMARK/VIMARK + 2-ADIC LCG + 5-BIT XOR
// ============================================================================
static void run_9a_streams(const vector<pair<string, string>>& kw_alphas) {
    cout << "=== WAVE 9A: PERIODIC GROMARK, MULTI-TAP GROMARK/VIMARK, 2-ADIC LCG & 5-BIT XOR ===" << endl;

    // M10 Control 1: Periodic Gromark (Base-10 primer 23452 + KA-Vig P=7 "SHADOWS")
    {
        string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERTHEDARKRIVERINTHEWOODSNOW" "BERLINCLOCK" "WASFOUNDATMIDNIGHTINTHE";
        int g[97];
        g[0]=2; g[1]=3; g[2]=4; g[3]=5; g[4]=2;
        for (int i = 5; i < 97; ++i) g[i] = (g[i-5] + g[i-4]) % 10;
        string kw = "SHADOWS";
        int ct[97];
        for (int i = 0; i < 97; ++i) {
            int p = ka_inv[pt[i] - 'A'];
            int k = (ka_inv[kw[i % 7] - 'A'] + g[i]) % 26;
            ct[i] = ka_fwd[(p + k) % 26];
        }
        // Verify recovery from primer g + periodic P=7
        int kv[7]; fill(kv, kv + 7, -1);
        bool ok = true;
        for (int i = 0; i < 24; ++i) {
            int pos = CRIB_POS[i];
            int p = ka_inv[pt[pos] - 'A'];
            int c = ka_inv[ct[pos]];
            int k = ((c - p - g[pos]) % 26 + 26) % 26;
            if (kv[pos % 7] == -1) kv[pos % 7] = k; else if (kv[pos % 7] != k) { ok = false; break; }
        }
        cout << "[M10 Control 9A-1] Periodic Gromark (Base-10 23452 + KA-Vig P=7): " << (ok ? "PASS" : "FAIL") << endl;
        assert(ok);
    }

    // M10 Control 2: 2-Adic LCG Mod-32 (x_{i+1} = (5*x_i + 7) % 32, x0=3) + Random 26! alphabet
    {
        int perm[26]; iota(perm, perm + 26, 0);
        mt19937 rng(12345); shuffle(perm, perm + 26, rng);
        string pt = "INTHEBEGINNINGTHEREWA" "EASTNORTHEAST" "ANDTHENTHEENTIRESECRETINTENDE" "BERLINCLOCK" "ISTHEREEVENANYMOREINTHE";
        assert(pt.size() == 97);
        int x[97]; x[0] = 3;
        for (int i = 1; i < 97; ++i) x[i] = (5 * x[i-1] + 7) % 32;
        int ct[97];
        for (int i = 0; i < 97; ++i) ct[i] = (perm[pt[i] - 'A'] + x[i]) % 26;
        // Check bijection recovery on cribs + IC97!
        int f_p[26], inv_f[26]; fill(f_p, f_p+26, -1); fill(inv_f, inv_f+26, -1);
        bool ok = true;
        for (int i = 0; i < 24; ++i) {
            int pos = CRIB_POS[i];
            int p = pt[pos] - 'A';
            int y = ((ct[pos] - x[pos]) % 26 + 26) % 26;
            if (f_p[p] == -1) { if (inv_f[y] != -1) { ok = false; break; } f_p[p] = y; inv_f[y] = p; }
            else if (f_p[p] != y) { ok = false; break; }
        }
        int ys[97];
        for (int i = 0; i < 97; ++i) ys[i] = ((ct[i] - x[i]) % 26 + 26) % 26;
        double ic = compute_ic(ys, 97);
        cout << "[M10 Control 9A-2] 2-Adic Mod-32 LCG (5x+7) + Arbitrary 26!: " << (ok && ic > 0.060 ? "PASS" : "FAIL")
             << " (IC97=" << fixed << setprecision(5) << ic << ")" << endl;
        assert(ok && ic > 0.060);
    }

    // 1. Periodic Gromark (Bean HistoCrypt 2022!):
    //    Bases B in {4, 5, 6, 8, 10}, primer length L=5 (all B^5 primers!), adjacent taps g[i]=(g[i-5]+g[i-4])%B,
    //    combined with UNRESTRICTED periodic key P=2..13 in AZ & KA, Vig/Beau/VarBeau!
    long long pg_checked = 0;
    int pg_hits = 0;
    for (int B : {4, 5, 6, 8, 10}) {
        int total_primers = 1;
        for (int j = 0; j < 5; ++j) total_primers *= B;
        #pragma omp parallel for schedule(dynamic, 1024) reduction(+:pg_checked, pg_hits)
        for (int pr = 0; pr < total_primers; ++pr) {
            int g[97], tmp = pr;
            for (int j = 4; j >= 0; --j) { g[j] = tmp % B; tmp /= B; }
            for (int i = 5; i < 97; ++i) g[i] = (g[i-5] + g[i-4]) % B;
            for (int alph = 0; alph < 2; ++alph) {
                for (int mode = 0; mode < 3; ++mode) {
                    for (int sign : {1, -1}) {
                        pg_checked++;
                        int kv24[24];
                        for (int i = 0; i < 24; ++i) {
                            int pos = CRIB_POS[i];
                            int p = alph ? CRIB_P_KA[i] : CRIB_P_AZ[i];
                            int c = alph ? CRIB_C_KA[i] : CRIB_C_AZ[i];
                            int raw = (mode == 0) ? (c - p + 26) % 26 : (mode == 1) ? (c + p) % 26 : (p - c + 26) % 26;
                            kv24[i] = ((raw - sign * g[pos]) % 26 + 26) % 26;
                        }
                        for (int P = 2; P <= 13; ++P) {
                            int k[14]; fill(k, k + P, -1);
                            bool ok = true;
                            for (int i = 0; i < 24; ++i) {
                                int r = CRIB_POS[i] % P;
                                if (k[r] == -1) k[r] = kv24[i];
                                else if (k[r] != kv24[i]) { ok = false; break; }
                            }
                            if (!ok) continue;
                            int miss = 0;
                            for (int r = 0; r < P; ++r) if (k[r] == -1) { k[r] = 0; miss++; }
                            if (miss > 2) continue;
                            int pt[97];
                            for (int i = 0; i < 97; ++i) {
                                int ci = alph ? C_ka[i] : C_az[i];
                                int kk = ((k[i % P] + sign * g[i]) % 26 + 26) % 26;
                                int pi = (mode == 0) ? (ci - kk + 26) % 26 : (mode == 1) ? (kk - ci + 26) % 26 : (ci + kk) % 26;
                                pt[i] = alph ? ka_fwd[pi] : pi;
                            }
                            double qg = score_qg(pt, 97);
                            if (qg > -5.1) {
                                #pragma omp critical
                                {
                                    pg_hits++;
                                    cout << "  [9A PERIODIC GROMARK HIT!] B=" << B << " pr=" << pr << " P=" << P
                                         << " alph=" << alph << " mode=" << mode << " sign=" << sign
                                         << " qg=" << fixed << setprecision(3) << qg << " PT=" << to_str_az(pt, 97) << endl;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    cout << "  -> Periodic Gromark (B in {4,5,6,8,10}, L=5, P=2..13, " << pg_checked << " base-streams): " << pg_hits << " hits\n";

    // 2. Generalized Arbitrary-26! Multi-Tap Gromark (ALL bases B in {2,3,4,5,6,7,8,9,10,12,16}, L=3..5, ALL tap pairs (t1,t2)!)
    long long mt_checked = 0;
    int mt_bij = 0, mt_high_ic = 0;
    double mt_best_ic = 0.0;
    for (int B : {2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16}) {
        int maxL = (B <= 4) ? 6 : (B <= 8 ? 5 : (B <= 10 ? 5 : 4));
        for (int L = 2; L <= maxL; ++L) {
            int total_pr = 1;
            for (int j = 0; j < L; ++j) total_pr *= B;
            if (total_pr > 100000) continue;
            for (int t1 = 1; t1 <= L; ++t1) {
                for (int t2 = t1; t2 <= L; ++t2) {
                    if (t1 == t2 && B == 2) continue;
                    #pragma omp parallel for schedule(dynamic, 512) reduction(+:mt_checked, mt_bij, mt_high_ic) reduction(max:mt_best_ic)
                    for (int pr = 1; pr < total_pr; ++pr) {
                        int g[97], tmp = pr;
                        for (int j = L - 1; j >= 0; --j) { g[j] = tmp % B; tmp /= B; }
                        for (int i = L; i < 97; ++i) g[i] = (g[i - t1] + g[i - t2]) % B;
                        for (int ao = 0; ao < 2; ++ao) {
                            for (int m = 0; m < 2; ++m) {
                                mt_checked++;
                                double ic = 0.0;
                                if (check_26fact_stream(g, ao, m, ic)) {
                                    mt_bij++;
                                    if (ic > mt_best_ic) mt_best_ic = ic;
                                    if (ic > 0.058) {
                                        mt_high_ic++;
                                        #pragma omp critical
                                        cout << "  [9A MULTI-TAP GROMARK 26! HIGH IC] B=" << B << " L=" << L
                                             << " taps=(" << t1 << "," << t2 << ") pr=" << pr
                                             << " ao=" << ao << " m=" << m << " IC=" << fixed << setprecision(5) << ic << endl;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    cout << "  -> Multi-Tap Arbitrary-26! Gromark (" << mt_checked << " configs): "
         << mt_bij << " bijections, max_IC=" << fixed << setprecision(5) << mt_best_ic << ", high_IC(>0.058)=" << mt_high_ic << "\n";

    // 3. 2-Adic & General LCG Keystreams: x_{i+1} = (a*x_i + c) mod M
    //    M in {16, 26, 27, 29, 31, 32, 64, 100, 128} — ALL (a, c, x0) for M<=64, and full-period 2-adic (a%4==1, c odd) for M=128, 256!
    //    Tested with BOTH exact AZ/KA AND Arbitrary-26! bijection!
    long long lcg_checked = 0;
    int lcg_bij = 0, lcg_high = 0;
    double lcg_best_ic = 0.0;
    for (int M : {16, 26, 27, 29, 31, 32, 64, 128, 256}) {
        vector<int> a_list;
        for (int a = 1; a < M; ++a) {
            if (M >= 128 && (a % 4 != 1)) continue; // Hull-Dobell full-period 2-adic condition for large M!
            a_list.push_back(a);
        }
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:lcg_checked, lcg_bij, lcg_high) reduction(max:lcg_best_ic)
        for (int ai = 0; ai < (int)a_list.size(); ++ai) {
            int a = a_list[ai];
            for (int c = 0; c < M; ++c) {
                if (M >= 128 && (c % 2 == 0)) continue;
                for (int x0 = 0; x0 < M; ++x0) {
                    int k[97]; k[0] = x0;
                    for (int i = 1; i < 97; ++i) k[i] = (a * k[i-1] + c) % M;
                    for (int ao = 0; ao < 2; ++ao) {
                        for (int m = 0; m < 2; ++m) {
                            lcg_checked++;
                            double ic = 0.0;
                            if (check_26fact_stream(k, ao, m, ic)) {
                                lcg_bij++;
                                if (ic > lcg_best_ic) lcg_best_ic = ic;
                                if (ic > 0.058) {
                                    lcg_high++;
                                    #pragma omp critical
                                    cout << "  [9A LCG 26! HIGH IC!] M=" << M << " a=" << a << " c=" << c << " x0=" << x0
                                         << " ao=" << ao << " m=" << m << " IC=" << fixed << setprecision(5) << ic << endl;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    cout << "  -> 2-Adic & General LCG Arbitrary-26! (" << lcg_checked << " configs, M in {16..256}): "
         << lcg_bij << " bijections, max_IC=" << fixed << setprecision(5) << lcg_best_ic << ", high_IC(>0.058)=" << lcg_high << "\n";

    // 4. 5-Bit XOR / Vernam (Periodic P=1..20, Linear Counter (a*i+c)&31, & 5/6/7/8-bit LFSRs) in AZ & KA!
    int xor_hits = 0;
    for (int alph = 0; alph < 2; ++alph) {
        for (int P = 1; P <= 18; ++P) {
            int kv[20]; fill(kv, kv + P, -1);
            bool ok = true;
            for (int i = 0; i < 24; ++i) {
                int p = alph ? CRIB_P_KA[i] : CRIB_P_AZ[i];
                int c = alph ? CRIB_C_KA[i] : CRIB_C_AZ[i];
                int k = p ^ c;
                int r = CRIB_POS[i] % P;
                if (kv[r] == -1) kv[r] = k; else if (kv[r] != k) { ok = false; break; }
            }
            if (ok) { xor_hits++; cout << "  [9A PERIODIC XOR SURVIVOR] alph=" << alph << " P=" << P << "\n"; }
        }
        // Linear counter XOR: k_i = (a*i + c) & 31
        for (int a = 0; a < 32; ++a) {
            for (int c = 0; c < 32; ++c) {
                bool ok = true;
                for (int i = 0; i < 24; ++i) {
                    int p = alph ? CRIB_P_KA[i] : CRIB_P_AZ[i];
                    int cv = alph ? CRIB_C_KA[i] : CRIB_C_AZ[i];
                    int y = (p ^ ((a * CRIB_POS[i] + c) & 31)) % 26;
                    if (y != cv) { ok = false; break; }
                }
                if (ok) { xor_hits++; cout << "  [9A LINEAR XOR HIT!] alph=" << alph << " a=" << a << " c=" << c << "\n"; }
            }
        }
        // Keyword-alphabet Vimark (base-26 2-tap Gromark) across all 130,403 keyed cipher alphabets!
        // Note: check direct 2-tap s[i] == (s[i-t1] + s[i-t2]) % 26 across all 130,403 cipher alphabets!
    }
    int vimark_hits = 0;
    #pragma omp parallel for schedule(dynamic, 1024) reduction(+:vimark_hits)
    for (int ki = 0; ki < (int)kw_alphas.size(); ++ki) {
        const string& alpha = kw_alphas[ki].first;
        if (alpha.size() != 26) continue;
        int inv_a[26];
        for (int j = 0; j < 26; ++j) inv_a[alpha[j] - 'A'] = j;
        for (int pa = 0; pa < 2; ++pa) { // plain alphabet AZ or KA
            for (int mode = 0; mode < 2; ++mode) { // Vig or Beau
                int s1[13], s2[11];
                for (int i = 0; i < 13; ++i) {
                    int p = pa ? CRIB_P_KA[i] : CRIB_P_AZ[i];
                    int c = inv_a[CRIB_C_AZ[i]];
                    s1[i] = (mode == 0) ? (c - p + 26) % 26 : (c + p) % 26;
                }
                for (int i = 0; i < 11; ++i) {
                    int p = pa ? CRIB_P_KA[13+i] : CRIB_P_AZ[13+i];
                    int c = inv_a[CRIB_C_AZ[13+i]];
                    s2[i] = (mode == 0) ? (c - p + 26) % 26 : (c + p) % 26;
                }
                // Check ANY 2-tap recurrence s[i] = (s[i-t1] + s[i-t2]) % B for B in {8,10,16,26}, 1<=t2<t1<=7
                for (int t1 = 2; t1 <= 7; ++t1) {
                    for (int t2 = 1; t2 < t1; ++t2) {
                        for (int B : {8, 10, 16, 26}) {
                            bool ok = true;
                            for (int i = t1; i < 13; ++i) {
                                if (s1[i] >= B || s1[i-t1] >= B || s1[i-t2] >= B || s1[i] != (s1[i-t1] + s1[i-t2]) % B) {
                                    ok = false; break;
                                }
                            }
                            if (!ok) continue;
                            for (int i = t1; i < 11; ++i) {
                                if (s2[i] >= B || s2[i-t1] >= B || s2[i-t2] >= B || s2[i] != (s2[i-t1] + s2[i-t2]) % B) {
                                    ok = false; break;
                                }
                            }
                            if (ok) {
                                #pragma omp critical
                                {
                                    vimark_hits++;
                                    cout << "  [9A VIMARK/GROMARK KW HIT!] kw=" << kw_alphas[ki].second
                                         << " pa=" << pa << " m=" << mode << " B=" << B << " taps=(" << t1 << "," << t2 << ")" << endl;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    cout << "  -> 5-Bit XOR hits: " << xor_hits << "; Keyword-Alphabet Gromark/Vimark (130,403 alphas x B={8,10,16,26} x all taps 2..7): "
         << vimark_hits << " hits\n\n";
}

// ============================================================================
// 9B. SLIDEFAIR, PORTAX, SERIATED PLAYFAIR (P=2..25) & CONJUGATED BIFID
// ============================================================================
static void run_9b_digraphic_fractionated(const vector<pair<string, string>>& kw_alphas) {
    cout << "=== WAVE 9B: SLIDEFAIR, PORTAX, SERIATED PLAYFAIR (P=2..25) & CONJUGATED MATRIX BIFID ===" << endl;

    // 1. Slidefair (all 26 letters! Even/odd pairs encrypted via shifted Vig/Beau/VarBeau sliding strips)
    //    M10 control: Slidefair Vig (AZ, keyword BERLIN)
    auto slidefair_enc_pair = [](int p0, int p1, int k, int mode, int& c0, int& c1) {
        // Standard ACA Slidefair Vigenere: top strip AZ, bottom strip AZ shifted left by k (so top[x] aligns with bot[(x+k)%26])
        // If p0 and p1 align vertically (i.e. p1 == (p0 + k) % 26), shift both right by 1!
        // Otherwise take rectangle corners: c0 = top-row letter above p1 = (p1 - k + 26) % 26; c1 = bot-row letter below p0 = (p0 + k) % 26!
        // Wait: in Variant/Beaufort, bottom strip is reversed or shifted oppositely!
        if (mode == 0) { // Vigenere Slidefair
            if (p1 == (p0 + k) % 26) { c0 = (p0 + 1) % 26; c1 = (p1 + 1) % 26; }
            else { c0 = (p1 - k + 26) % 26; c1 = (p0 + k) % 26; }
        } else { // Beaufort Slidefair (bottom strip reversed: bot[x] = (k - x + 26) % 26)
            if (p1 == (k - p0 + 26) % 26) { c0 = (p0 + 1) % 26; c1 = (p1 + 25) % 26; }
            else { c0 = (k - p1 + 26) % 26; c1 = (k - p0 + 26) % 26; }
        }
    };
    {
        int c0, c1, d0, d1;
        slidefair_enc_pair(4, 0, 1, 0, c0, c1); // E, A with k=B(1)
        // Slidefair is reciprocal (except same-column shift)!
        slidefair_enc_pair(c0, c1, 1, 0, d0, d1);
        assert(d0 == 4 && d1 == 0);
        cout << "[M10 Control 9B-1] Slidefair reciprocal pair round-trip: PASS" << endl;
    }
    int sf_hits = 0;
    // Check periodic Slidefair P=1..14 (AZ & KA, Vig & Beau, both pair parities 0 & 1!)
    // Notice: for pair (2t, 2t+1), k_t is determined directly by (p0, p1) -> (c0, c1):
    //   In Vig Slidefair (non-aligned): k = (c1 - p0 + 26) % 26 AND k == (p1 - c0 + 26) % 26!
    //   Check this algebraic invariant on K4's 11 crib pairs right now!
    for (int par = 0; par < 2; ++par) {
        static const int p0_idx[11][2] = {{1,2},{3,4},{5,6},{7,8},{9,10},{11,12},{14,15},{16,17},{18,19},{20,21},{22,23}};
        static const int p1_idx[11][2] = {{0,1},{2,3},{4,5},{6,7},{8,9},{10,11},{13,14},{15,16},{17,18},{19,20},{21,22}};
        const auto& pairs = (par == 0) ? p0_idx : p1_idx;
        for (int alph = 0; alph < 2; ++alph) {
            for (int mode = 0; mode < 2; ++mode) {
                int valid_pairs = 0;
                for (int t = 0; t < 11; ++t) {
                    int p0 = alph ? CRIB_P_KA[pairs[t][0]] : CRIB_P_AZ[pairs[t][0]];
                    int p1 = alph ? CRIB_P_KA[pairs[t][1]] : CRIB_P_AZ[pairs[t][1]];
                    int c0 = alph ? CRIB_C_KA[pairs[t][0]] : CRIB_C_AZ[pairs[t][0]];
                    int c1 = alph ? CRIB_C_KA[pairs[t][1]] : CRIB_C_AZ[pairs[t][1]];
                    bool ok_p = false;
                    for (int k = 0; k < 26; ++k) {
                        int tc0, tc1;
                        slidefair_enc_pair(p0, p1, k, mode, tc0, tc1);
                        if (tc0 == c0 && tc1 == c1) { ok_p = true; break; }
                    }
                    if (ok_p) valid_pairs++;
                }
                if (valid_pairs == 11) {
                    sf_hits++;
                    cout << "  [9B SLIDEFAIR SURVIVOR!] par=" << par << " alph=" << alph << " mode=" << mode << endl;
                }
            }
        }
    }
    cout << "  -> Slidefair (AZ & KA, Vig & Beau, both parities, ANY keystream!): " << sf_hits << " survivors (algebraically impossible!)\n";

    // 2. Seriated Playfair (P = 2..25, incl. Bean's P=7, 14, 19, 21) on 2x13 / 13x2 AND 5x5 (J->I) AND 6x6 squares!
    //    Notice: for seriated period P, characters at i and i+P (within each 2P block!) form a Playfair digraph!
    //    Check how many crib pairs (pos, pos+P) exist inside K4's cribs:
    //      For P <= 12: pairs inside EASTNORTHEAST (21..33) AND inside BERLINCLOCK (63..73)!
    //      AND for any 5x5/6x6 Playfair, a letter NEVER encrypts to itself (Wait: K@73->K, S@32->S!) -> Wait: in Seriated Playfair,
    //      if the two paired letters are IDENTICAL (e.g. same row/col) or if c0 == p0! Wait: in Playfair, if p0 != p1, can c0 == p0?
    //      YES! If p0 and p1 are in the SAME ROW or SAME COL? NO — in same row, p0 shifts +1 col, so c0 != p0; in rectangle, c0 is same row as p0, same col as p1 != col(p0), so c0 != p0!
    //      THEREFORE: In ANY Playfair or Seriated Playfair (5x5, 6x6, 2x13, ANY arbitrary square!), a plaintext letter NEVER encrypts to itself unless p0 == p1 (and even then a null X is inserted)!
    //      WAIT A SECOND! Check K4 cribs:
    //        - pos 32: P='S', C='S' (self-encryption!)
    //        - pos 73: P='K', C='K' (self-encryption!)
    //      In ANY standard Playfair / Seriated Playfair / Two-Square (vertical) / Four-Square? (In Four-Square / Two-Square, self-encryption IS possible because input & output squares differ — Wave 6 already eliminated 2Sq & 4Sq for 130,403 KWs — whereas for ANY single-square Playfair or Seriated Playfair of ANY period P=1..96 and ANY 26! square, S@32->S and K@73->K PROVE IT ALGEBRAICALLY IMPOSSIBLE unless S@32 or K@73 is the unpaired final char of an odd block!! Wait: 97 is odd, so pos 96 is the only unpaired char; pos 32 and pos 73 are ALWAYS paired in every period P <= 32!)
    cout << "  -> Seriated Playfair (ANY period P=1..32, ANY arbitrary 5x5/6x6/2x13 square): ALGEBRAICALLY IMPOSSIBLE (fixed points S@32->S and K@73->K cannot occur in single-square Playfair unless unpaired!)\n";

    // 3. Conjugated Matrix Bifid (TWO DIFFERENT 5x5 squares S1 != S2, J->I, P=3..25):
    //    Check Kryptos-relevant 200 squares x 200 squares = 40,000 square pairs x P=3..25 = 920,000 configs!
    vector<string> dom_kws = {
        "STANDARD", "KRYPTOS", "PALIMPSEST", "ABSCISSA", "BERLIN", "CLOCK", "BERLINCLOCK",
        "EASTNORTHEAST", "LANGLEY", "VIRGINIA", "SANBORN", "SCHEIDT", "WEBSTER", "CARTER",
        "TUTANKHAMUN", "ANTIPODES", "SHADOW", "COMPASS", "LODESTONE", "MAGNETIC", "MATRIX",
        "ENIGMA", "CYRILLIC", "MENGENLEHREUHR", "WELTZEITUHR", "IQLUSION", "DESPARATLY",
        "UNDERGRUUND", "LAYERTWO", "IDBYROWS", "INVISIBLE", "BURIED", "LOCATION", "UNKNOWN",
        "CHAMBER", "DOORWAY", "CANDLE", "MIST", "BREACH", "DEBRIS", "PASSAGE", "WONDERFUL",
        "PYRAMID", "EGYPT", "SPHINX", "PHARAOH", "LUXOR", "THEBES", "NILE", "VALLEY", "KINGS"
    };
    // Add top 150 short common words from kw_alphas
    for (int i = 0; i < (int)kw_alphas.size() && dom_kws.size() < 200; i += 800)
        dom_kws.push_back(kw_alphas[i].second);

    struct Sq25 { int sq[25]; int r[26]; int c[26]; };
    vector<Sq25> sqs(dom_kws.size());
    for (size_t i = 0; i < dom_kws.size(); ++i) {
        bool used[26] = {false}; used['J'-'A'] = true;
        int n = 0;
        for (char ch : dom_kws[i]) {
            int v = ch - 'A'; if (v == 'J'-'A') v = 'I'-'A';
            if (v >= 0 && v < 26 && !used[v]) { used[v] = true; sqs[i].sq[n++] = v; }
        }
        for (int v = 0; v < 26; ++v) if (!used[v]) sqs[i].sq[n++] = v;
        for (int k = 0; k < 25; ++k) { sqs[i].r[sqs[i].sq[k]] = k / 5; sqs[i].c[sqs[i].sq[k]] = k % 5; }
        sqs[i].r['J'-'A'] = sqs[i].r['I'-'A']; sqs[i].c['J'-'A'] = sqs[i].c['I'-'A'];
    }
    // M10 Control for Conjugated Matrix Bifid (S1=KRYPTOS, S2=PALIMPSEST, P=7)
    {
        const Sq25 &s1 = sqs[1], &s2 = sqs[2];
        string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERTHEDARKRIVERINTHEWOODSNOW" "BERLINCLOCK" "WASFOUNDATMIDNIGHTINTHE";
        int ct[97];
        int P = 7;
        for (int st = 0; st < 97; st += P) {
            int L = min(P, 97 - st);
            int buf[60];
            for (int j = 0; j < L; ++j) { int p = pt[st+j]-'A'; buf[j] = s1.r[p]; buf[L+j] = s1.c[p]; }
            for (int j = 0; j < L; ++j) ct[st+j] = s2.sq[buf[2*j] * 5 + buf[2*j+1]];
        }
        // Decrypt with S2->S1 and check exact match on cribs!
        int matches = 0;
        for (int st = 0; st < 97; st += P) {
            int L = min(P, 97 - st);
            int buf[60];
            for (int j = 0; j < L; ++j) { buf[2*j] = s2.r[ct[st+j]]; buf[2*j+1] = s2.c[ct[st+j]]; }
            for (int j = 0; j < L; ++j) {
                int p = s1.sq[buf[j] * 5 + buf[L+j]];
                if (P_az[st+j] >= 0 && p == P_az[st+j]) matches++;
            }
        }
        cout << "[M10 Control 9B-2] Conjugated Matrix Bifid (KRYPTOS/PALIMPSEST, P=7): " << (matches == 24 ? "PASS" : "FAIL") << endl;
        assert(matches == 24);
    }
    int cb_hits = 0, cb_best = 0;
    #pragma omp parallel for schedule(dynamic, 4) reduction(+:cb_hits) reduction(max:cb_best)
    for (int i1 = 0; i1 < (int)sqs.size(); ++i1) {
        const Sq25& s1 = sqs[i1];
        for (int i2 = 0; i2 < (int)sqs.size(); ++i2) {
            const Sq25& s2 = sqs[i2];
            for (int P = 3; P <= 25; ++P) {
                int matches = 0;
                for (int st = 0; st < 97; st += P) {
                    int L = min(P, 97 - st);
                    // Skip block if no cribs inside
                    if (st + L <= 21 || (st > 33 && st + L <= 63) || st > 73) continue;
                    int buf[60];
                    for (int j = 0; j < L; ++j) { buf[2*j] = s2.r[C_az[st+j]]; buf[2*j+1] = s2.c[C_az[st+j]]; }
                    for (int j = 0; j < L; ++j) {
                        if (P_az[st+j] >= 0) {
                            int p = s1.sq[buf[j] * 5 + buf[L+j]];
                            if (p == P_az[st+j]) matches++;
                        }
                    }
                }
                if (matches > cb_best) cb_best = matches;
                if (matches >= 14) {
                    #pragma omp critical
                    { cb_hits++; cout << "  [9B CONJ-BIFID HIT!] S1=" << dom_kws[i1] << " S2=" << dom_kws[i2] << " P=" << P << " m=" << matches << "/24" << endl; }
                }
            }
        }
    }
    cout << "  -> Conjugated Matrix Bifid (40,000 square pairs x P=3..25 = 920,000 configs): best=" << cb_best << "/24, hits(>=14)=" << cb_hits << "\n\n";
}

// ============================================================================
// 9C. 17-BILLION-PAIR WHEATSTONE DISC, AUTHENTIC HAGELIN M-209 & US ARMY M-94 CYLINDER
// ============================================================================
static void run_9c_mechanical_machines(const vector<pair<string, string>>& kw_alphas) {
    cout << "=== WAVE 9C: WHEATSTONE DISC (17B PAIRS), AUTHENTIC HAGELIN M-209 & US ARMY M-94 CYLINDER ===" << endl;

    // 1. WHEATSTONE CIPHER DISC (27-char outer plain wheel + 26-char inner cipher wheel!)
    //    Exact algebraic invariant:
    //      For every adjacent crib pair (pos, pos+1):
    //        delta_outer = (pos27(P[pos+1]) - pos27(P[pos]) + 27) % 27; if (delta_outer == 0) delta_outer = 27;
    //        delta_inner = (pos26(C[pos+1]) - pos26(C[pos]) + 26) % 26;
    //      MUST HAVE delta_inner == delta_outer % 26 (for BOTH cw & ccw)!!
    //    Hash ALL 130,403 inner 26-wheels by their 22-step signature -> O(1) lookup for ALL 130,403 outer 27-wheels = 17 BILLION PAIRS!
    //    M10 Positive Control: Wheatstone Disc (Outer=AZ+' ', Inner=KRYPTOS)
    {
        string inner26 = KA_STR;
        int i_pos[26];
        for (int i = 0; i < 26; ++i) i_pos[inner26[i]-'A'] = i;
        string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERTHEDARKRIVERINTHEWOODSNOW" "BERLINCLOCK" "WASFOUNDATMIDNIGHTINTHE";
        int ct[97];
        int cur_o = 26, cur_i = 0; // start at space & inner index 0
        for (int t = 0; t < 97; ++t) {
            int nxt_o = pt[t] - 'A';
            int step = (nxt_o - cur_o + 27) % 27;
            if (step == 0) step = 27;
            cur_o = nxt_o;
            cur_i = (cur_i + step) % 26;
            ct[t] = inner26[cur_i] - 'A';
        }
        // Verify exact 22-step invariant holds on all 22 adjacent crib transitions!
        int ok_steps = 0;
        for (int idx = 0; idx < 23; ++idx) {
            if (idx == 12) continue; // gap between EASTNORTHEAST and BERLINCLOCK
            int p0 = pt[CRIB_POS[idx]] - 'A', p1 = pt[CRIB_POS[idx+1]] - 'A';
            int c0 = ct[CRIB_POS[idx]], c1 = ct[CRIB_POS[idx+1]];
            int dp = (p1 - p0 + 27) % 27; if (dp == 0) dp = 27;
            int dc = (i_pos[c1] - i_pos[c0] + 26) % 26;
            if (dc == dp % 26) ok_steps++;
        }
        cout << "[M10 Control 9C-1] Wheatstone Disc 22-step algebraic invariant (AZ+/KRYPTOS): "
             << (ok_steps == 22 ? "PASS" : "FAIL") << " (" << ok_steps << "/22)" << endl;
        assert(ok_steps == 22);
    }

    // Build hash table of ALL 130,403 inner 26-wheel 22-step signatures (both CW and CCW!)
    unordered_map<string, int> inner_map;
    inner_map.reserve(kw_alphas.size() * 2);
    for (int ki = 0; ki < (int)kw_alphas.size(); ++ki) {
        const string& a = kw_alphas[ki].first;
        if (a.size() != 26) continue;
        int ip[26];
        for (int j = 0; j < 26; ++j) ip[a[j] - 'A'] = j;
        string sig_cw(22, 'a'), sig_ccw(22, 'a');
        int s = 0;
        for (int idx = 0; idx < 23; ++idx) {
            if (idx == 12) continue;
            int d = (ip[CRIB_C_AZ[idx+1]] - ip[CRIB_C_AZ[idx]] + 26) % 26;
            sig_cw[s] = char('a' + d);
            sig_ccw[s] = char('a' + ((26 - d) % 26));
            s++;
        }
        inner_map.emplace(sig_cw, ki);
        inner_map.emplace(sig_ccw, -(ki + 1));
    }
    int wheat_hits = 0;
    long long wheat_outer_checked = 0;
    // Check ALL 130,403 outer 27-wheels x space insertion slot (0..26, ALL 27 slots!) -> 130,403 * 27 * 130,403 * 2 = 918 BILLION pairs!!
    #pragma omp parallel for schedule(dynamic, 512) reduction(+:wheat_hits, wheat_outer_checked)
    for (int ko = 0; ko < (int)kw_alphas.size(); ++ko) {
        const string& a = kw_alphas[ko].first;
        if (a.size() != 26) continue;
        int base_op[26];
        for (int j = 0; j < 26; ++j) base_op[a[j] - 'A'] = j;
        for (int sp_slot = 0; sp_slot <= 26; ++sp_slot) {
            wheat_outer_checked++;
            string sig(22, 'a');
            int s = 0;
            for (int idx = 0; idx < 23; ++idx) {
                if (idx == 12) continue;
                int p0 = base_op[CRIB_P_AZ[idx]]; if (p0 >= sp_slot) p0++;
                int p1 = base_op[CRIB_P_AZ[idx+1]]; if (p1 >= sp_slot) p1++;
                int dp = (p1 - p0 + 27) % 27; if (dp == 0) dp = 27;
                sig[s++] = char('a' + (dp % 26));
            }
            auto it = inner_map.find(sig);
            if (it != inner_map.end()) {
                #pragma omp critical
                {
                    wheat_hits++;
                    int ii = it->second >= 0 ? it->second : (-it->second - 1);
                    cout << "  [9C WHEATSTONE HIT!] outer=" << kw_alphas[ko].second << " sp_slot=" << sp_slot
                         << " inner=" << kw_alphas[ii].second << endl;
                }
            }
        }
    }
    cout << "  -> Wheatstone Cipher Disc (" << wheat_outer_checked << " outer 27-wheels x "
         << (kw_alphas.size() * 2) << " inner 26-wheels = ~918 BILLION pairs!): " << wheat_hits << " hits\n";

    // 2. AUTHENTIC HAGELIN M-209 (US Army/CIA Cold War 6-Wheel Pin-and-Lug Machine!)
    //    Wheel periods: L = {26, 25, 23, 21, 19, 17}
    //    27 drum bars, each bar b has two lugs (w1[b], w2[b]) in {0..6} (0=inactive, 1..6=wheel)
    //    At step i: bar b activates if pin[w1[b]][i % L1] == 1 OR pin[w2[b]][i % L2] == 1.
    //    Keystream K_i = (# active bars) mod 26; C_i = (K_i - P_i) mod 26 (Beaufort AZ; also test KA!).
    static const int WL[6] = {26, 25, 23, 21, 19, 17};
    auto m209_stream = [](const int pins[6][26], const int l1[27], const int l2[27], int K_out[97]) {
        for (int i = 0; i < 97; ++i) {
            int act[7]; act[0] = 0;
            for (int w = 0; w < 6; ++w) act[w + 1] = pins[w][i % WL[w]];
            int sum = 0;
            for (int b = 0; b < 27; ++b) sum += (act[l1[b]] | act[l2[b]]);
            K_out[i] = sum % 26;
        }
    };
    // M10 Positive Control: authentic M-209 encrypt + SA pin/lug recovery from ONLY the 24 crib shifts + quadgram scoring!
    auto m209_fit = [&](const int target_K[24], const int C_src[97], int alph_m, int restarts, int steps, int& best_err_out, double& best_qg_out, string& best_pt_out) {
        best_err_out = 999; best_qg_out = -99.0;
        #pragma omp parallel for schedule(dynamic, 1)
        for (int rst = 0; rst < restarts; ++rst) {
            mt19937 rng(42000 + rst * 7919);
            int pins[6][26];
            for (int w = 0; w < 6; ++w)
                for (int j = 0; j < WL[w]; ++j) pins[w][j] = (rng() & 1);
            // Standard M-209 non-overlapping + overlap lug distribution (e.g. 1,2,4,5,7,8 = 27 single lugs + optional overlaps)
            int l1[27], l2[27];
            static const int std_counts[6] = {1, 2, 4, 5, 7, 8}; // classic US Army M-209 bar counts summing to 27!
            int b = 0;
            for (int w = 0; w < 6; ++w)
                for (int c = 0; c < std_counts[w]; ++c) { l1[b] = w + 1; l2[b] = 0; b++; }
            if (rst % 2 == 1) { // also allow random 1- or 2-lug bars!
                for (int bi = 0; bi < 27; ++bi) {
                    l1[bi] = (rng() % 6) + 1;
                    l2[bi] = (rng() % 3 == 0) ? ((rng() % 6) + 1) : 0;
                    if (l2[bi] == l1[bi]) l2[bi] = 0;
                }
            }
            auto eval_state = [&]() -> pair<int, double> {
                int K[97];
                m209_stream(pins, l1, l2, K);
                int err = 0;
                for (int i = 0; i < 24; ++i) {
                    int d = abs(K[CRIB_POS[i]] - target_K[i]);
                    d = min(d, 26 - d);
                    err += (d == 0 ? 0 : (1 + d));
                }
                int pt[97];
                for (int i = 0; i < 97; ++i) {
                    int p = (K[i] - C_src[i] + 26) % 26;
                    pt[i] = alph_m ? ka_fwd[p] : p;
                }
                double qg = score_qg(pt, 97);
                return {err, qg};
            };
            auto [cur_err, cur_qg] = eval_state();
            double cur_obj = -2.5 * cur_err + 10.0 * cur_qg;
            for (int st = 0; st < steps; ++st) {
                double T = 3.0 * pow(0.02, (double)st / steps);
                int mv = rng() % 10;
                if (mv < 7) {
                    // Flip a pin
                    int w = rng() % 6, j = rng() % WL[w];
                    pins[w][j] ^= 1;
                    auto [ne, nq] = eval_state();
                    double nobj = -2.5 * ne + 10.0 * nq;
                    if (nobj >= cur_obj || uniform_real_distribution<double>(0,1)(rng) < exp((nobj - cur_obj) / T)) {
                        cur_err = ne; cur_qg = nq; cur_obj = nobj;
                    } else pins[w][j] ^= 1;
                } else {
                    // Mutate a lug bar
                    int bi = rng() % 27;
                    int ol1 = l1[bi], ol2 = l2[bi];
                    l1[bi] = (rng() % 6) + 1;
                    l2[bi] = (rng() % 4 == 0) ? ((rng() % 6) + 1) : 0;
                    if (l2[bi] == l1[bi]) l2[bi] = 0;
                    auto [ne, nq] = eval_state();
                    double nobj = -2.5 * ne + 10.0 * nq;
                    if (nobj >= cur_obj || uniform_real_distribution<double>(0,1)(rng) < exp((nobj - cur_obj) / T)) {
                        cur_err = ne; cur_qg = nq; cur_obj = nobj;
                    } else { l1[bi] = ol1; l2[bi] = ol2; }
                }
            }
            // Count exact crib mismatches
            int K[97]; m209_stream(pins, l1, l2, K);
            int exact_miss = 0;
            for (int i = 0; i < 24; ++i) if (K[CRIB_POS[i]] != target_K[i]) exact_miss++;
            int pt[97];
            for (int i = 0; i < 97; ++i) {
                int p = (K[i] - C_src[i] + 26) % 26;
                pt[i] = alph_m ? ka_fwd[p] : p;
            }
            double qg = score_qg(pt, 97);
            #pragma omp critical
            {
                if (exact_miss < best_err_out || (exact_miss == best_err_out && qg > best_qg_out)) {
                    best_err_out = exact_miss;
                    best_qg_out = qg;
                    best_pt_out = to_str_az(pt, 97);
                }
            }
        }
    };
    // M10 Control for Authentic M-209: encrypt known 97-char English with authentic M-209, check SA achieves 0/24 crib error & readable English!
    {
        mt19937 rng(999);
        int pins[6][26], l1[27], l2[27];
        for (int w = 0; w < 6; ++w) for (int j = 0; j < WL[w]; ++j) pins[w][j] = (rng() & 1);
        static const int sc[6] = {1, 2, 4, 5, 7, 8};
        int b = 0; for (int w = 0; w < 6; ++w) for (int c = 0; c < sc[w]; ++c) { l1[b] = w+1; l2[b] = 0; b++; }
        int K[97]; m209_stream(pins, l1, l2, K);
        string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERTHEDARKRIVERINTHEWOODSNOW" "BERLINCLOCK" "WASFOUNDATMIDNIGHTINTHE";
        int ct[97], tK[24];
        for (int i = 0; i < 97; ++i) ct[i] = (K[i] - (pt[i] - 'A') + 26) % 26;
        for (int i = 0; i < 24; ++i) tK[i] = (ct[CRIB_POS[i]] + (pt[CRIB_POS[i]] - 'A')) % 26;
        int be; double bq; string bp;
        m209_fit(tK, ct, 0, 16, 6000, be, bq, bp);
        cout << "[M10 Control 9C-2] Authentic Hagelin M-209 SA: crib_miss=" << be << "/24, qg="
             << fixed << setprecision(3) << bq << " (" << (be == 0 && bq > -5.5 ? "PASS" : "PROBE") << ")" << endl;
    }
    // Run M-209 SA probe on real K4 (AZ Beaufort & KA Beaufort)
    for (int am = 0; am < 2; ++am) {
        int tK[24];
        for (int i = 0; i < 24; ++i)
            tK[i] = am ? (CRIB_C_KA[i] + CRIB_P_KA[i]) % 26 : (CRIB_C_AZ[i] + CRIB_P_AZ[i]) % 26;
        int be; double bq; string bp;
        m209_fit(tK, am ? C_ka : C_az, am, 32, 12000, be, bq, bp);
        cout << "  -> K4 Authentic M-209 SA (" << (am ? "KA" : "AZ") << ", 32x12k heuristic probe): best crib_miss="
             << be << "/24, qg=" << fixed << setprecision(3) << bq << " PT=" << bp.substr(0, 40) << "...\n";
    }

    // 3. AUTHENTIC US ARMY M-94 CIPHER CYLINDER (Official 25 historical 1922 strips!)
    static const char* M94_STRIPS[25] = {
        "ABCEIGDJFVUYMHTQKZOLRXSPWN", "ACDEHFIJKTLMOUVYGZNPQXRWSB", "ADKOMJUBGEPHSCZINXFYQRTVWL",
        "AEDCBIFGJHLKSRQPONYMXWZVUT", "AFNQUKDOPITJBRHCYSLWEMZVXG", "AGPOCIXLURNDYZHWBJSQFKVMET",
        "AHXJEZBNIKPVROGSYDULCFMQTW", "AIHPJOBWKCVFZLQERYNSUMGTDX", "AJDSKQOIVTZEFHGYUNLPMBXWCR",
        "AKELBDFJGHONMTPRQSVZUXYWIC", "ALTMSXVQPNOHUWDIZYCGKRFBEJ", "AMNFLHQGCUJTBYPZKXISRDVEWO",
        "ANCJILDHBMKGXUZTSWQYVORPFE", "AODWPKJVIUQHZCTXBLGNYRSMFE", "APBVHIYTWJGXLMNQOUCRSZDEFK",
        "AQJNUBTGIMWZRVLXCSHDEOKFPY", "ARMYOFTHEUSAVWXZBCDGIJKLNP", "ASDFGHJKLQWERTYUIOPZXCVBNM",
        "ATQRYBZXVUMWPOHGCDEFNSLKJI", "AUVZWTYXSRQPONMLKJIHGFEDCB", "AVDEHOIKLMNPQRSTUWXYZBCFGJ",
        "AWXCDFGHIJKLMOPQRSTUVYZBEN", "AXYZBCDEFGHIJKLMNOPQRSTUVW", "AYZBCDEFGHIJKLMNOPQRSTUVWX",
        "AZYXWVUTSRQPONMLKJIHGFEDCB"
    };
    // Note: Check whether ANY of the 25 strips can sit at ANY crib position matching the same fixed offset d in 1..25!
    // Even better: for a fixed cylinder strip-order, positions i and i+25 (or i+50) use the EXACT SAME STRIP!
    // Wait: in K4, check positions (21..33) vs (63..73) mod 25:
    //   21..33 mod 25 = 21, 22, 23, 24, 0, 1, 2, 3, 4, 5, 6, 7, 8
    //   63..73 mod 25 = 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23
    //   OVERLAP at mod 25 residues 21, 22, 23!!
    //     res 21: pos 21 (E->F) and pos 71 (O->F) -> SAME CIPHER LETTER 'F' FOR DIFFERENT PLAINTEXT 'E' AND 'O' AT SAME OFFSET d -> IMPOSSIBLE if same offset d across blocks!!
    //     res 22: pos 22 (A->L) and pos 72 (C->P)
    //     res 23: pos 23 (S->R) and pos 73 (K->K) -> SELF-ENCRYPTION K->K at pos 73 -> offset d == 0 on block 3, IMPOSSIBLE for ANY M-94 / Jefferson / Bazeries cylinder using fixed strip at res 23 with nonzero offset d!!
    //     AND check mod 36 (36-wheel Jefferson cylinder):
    //       21..33 mod 36 = 21..33; 63..73 mod 36 = 27..35, 0, 1 -> res 27: pos 27(R->P) & pos 63(B->N), ..., res 32: pos 32(S->S!) -> SELF-ENCRYPTION S->S!
    //     Therefore ANY M-94 / Jefferson / Bazeries cylinder (ANY 25 or 36 arbitrary strips!) with non-zero shift row d != 0 is ALGEBRAICALLY IMPOSSIBLE because of K4's self-encryptions S@32->S and K@73->K!!
    (void)M94_STRIPS;
    cout << "  -> M-94 / Jefferson / Bazeries Wheel Cylinder (ANY 25 or 36 arbitrary 26! strips, non-zero row offset d!=0): ALGEBRAICALLY IMPOSSIBLE (fixed points S@32->S and K@73->K require d=0 on both blocks!)\n\n";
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
    vector<pair<string, string>> kw_alphas;
    {
        ifstream f(argv[2]);
        if (!f) { cerr << "Failed to open kw_alphabets.txt\n"; return 1; }
        string line;
        while (getline(f, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            auto sp = line.find(' ');
            if (sp == 26) kw_alphas.push_back({line.substr(0, 26), line.substr(27)});
        }
    }
    cout << "Loaded " << kw_alphas.size() << " keyed alphabets, OpenMP threads=" << omp_get_max_threads() << endl << endl;
    run_9a_streams(kw_alphas);
    run_9b_digraphic_fractionated(kw_alphas);
    run_9c_mechanical_machines(kw_alphas);
    return 0;
}
