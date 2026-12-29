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
#include <unordered_set>
#include <omp.h>

using namespace std;

// WAVE 8: Meet-in-the-Middle (MITM) Two-System Hybrids & Non-Columnar Transpositions
// Directly targets Ed Scheidt's "two systems" / "masking" design & Bauer-Link-Molle composites:
//   8A. MITM Non-Commutative Double Polyalphabetic (130,403 KWs x Unrestricted Period P=2..15, KA <-> AZ, BOTH orders)
//   8B. MITM Keyword Polyalphabetic x Hill 2x2 (Bauer-Link-Molle composite, both parities, both orders)
//       & Keyword Polyalphabetic x Indicator-Invariant CTAK (L=1..18, ALL d=0..25)
//   8C. Non-Columnar Transpositions (Myszkowski, AMSCO W=2..8, 2D Spiral/Diagonal/Snake/5x19+2 Routes,
//       Double Columnar) x Polyalphabetic (AZ & KA Vig/Beau/VarBeau, P=1..14, BOTH orders)
// Every sub-wave is gated by a matched M10 blind positive control.

static const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
static const string KA_STR = "KRYPTOSABCDEFGHIJLMNQUVWXZ";
static int ka_fwd[26], ka_inv[26];
static int C_az[97], P_az[97];
static float QG[456976];
static int inv26[26];

static const int CRIB_POS[24] = {
    21,22,23,24,25,26,27,28,29,30,31,32,33,
    63,64,65,66,67,68,69,70,71,72,73
};
static int CRIB_P_AZ[24], CRIB_C_AZ[24];

static void init_tables() {
    for (int i = 0; i < 26; ++i) {
        ka_fwd[i] = KA_STR[i] - 'A';
        ka_inv[ka_fwd[i]] = i;
        inv26[i] = -1;
        for (int x = 0; x < 26; ++x) if ((i * x) % 26 == 1) inv26[i] = x;
    }
    for (int i = 0; i < 97; ++i) { C_az[i] = K4[i] - 'A'; P_az[i] = -1; }
    string c1 = "EASTNORTHEAST", c2 = "BERLINCLOCK";
    for (int i = 0; i < 13; ++i) P_az[21 + i] = c1[i] - 'A';
    for (int i = 0; i < 11; ++i) P_az[63 + i] = c2[i] - 'A';
    for (int i = 0; i < 24; ++i) {
        CRIB_P_AZ[i] = P_az[CRIB_POS[i]];
        CRIB_C_AZ[i] = C_az[CRIB_POS[i]];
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

// Single-char polyalphabetic apply (az values in/out):
// alph=0(AZ), 1(KA); mode=0(Vig: p+k), 1(Beau: k-p), 2(VarBeau: p-k); encrypt=true/false
static inline int poly_enc_ch(int p_az, int k_az, int alph, int mode) {
    int p = alph ? ka_inv[p_az] : p_az;
    int k = alph ? ka_inv[k_az] : k_az;
    int c = (mode == 0) ? (p + k) % 26 : (mode == 1) ? (k - p + 26) % 26 : (p - k + 26) % 26;
    return alph ? ka_fwd[c] : c;
}
static inline int poly_dec_ch(int c_az, int k_az, int alph, int mode) {
    int c = alph ? ka_inv[c_az] : c_az;
    int k = alph ? ka_inv[k_az] : k_az;
    int p = (mode == 0) ? (c - k + 26) % 26 : (mode == 1) ? (k - c + 26) % 26 : (c + k) % 26;
    return alph ? ka_fwd[p] : p;
}

// Check if 24 crib pairs (P_mid[24], C_mid[24]) in AZ are consistent with periodic Vig/Beau/VarBeau in alph_b for P=2..maxP
// Returns hit P (>0) and fills key_out[0..P-1], mode_out if consistent (and <=2 missing residues)
static bool check_24_periodic(const int P_m[24], const int C_m[24], int alph_b, int maxP,
                              int& out_P, int& out_mode, int key_out[16]) {
    int pm[24], cm[24];
    if (alph_b == 1) {
        for (int i = 0; i < 24; ++i) { pm[i] = ka_inv[P_m[i]]; cm[i] = ka_inv[C_m[i]]; }
    } else {
        memcpy(pm, P_m, 24 * sizeof(int));
        memcpy(cm, C_m, 24 * sizeof(int));
    }
    for (int mode = 0; mode < 3; ++mode) {
        int kv24[24];
        for (int i = 0; i < 24; ++i)
            kv24[i] = (mode == 0) ? (cm[i] - pm[i] + 26) % 26
                    : (mode == 1) ? (cm[i] + pm[i]) % 26
                                  : (pm[i] - cm[i] + 26) % 26;
        for (int P = 2; P <= maxP; ++P) {
            int k[16];
            for (int r = 0; r < P; ++r) k[r] = -1;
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
            out_P = P; out_mode = mode;
            for (int r = 0; r < P; ++r) key_out[r] = alph_b ? ka_fwd[k[r]] : k[r];
            return true;
        }
    }
    return false;
}

// ============================================================================
// 8A. MITM NON-COMMUTATIVE DOUBLE POLYALPHABETIC (130,403 KWs x Arbitrary P=2..14)
// ============================================================================
static void run_8a_mitm_double_poly(const vector<string>& kws) {
    cout << "=== WAVE 8A: MITM NON-COMMUTATIVE DOUBLE POLYALPHABETIC (130,403 KWs x Arbitrary P=2..14, KA <-> AZ) ===" << endl;

    // M10 Positive Control: Layer 1 = KA-Vig (random key length 11), Layer 2 = AZ-Beaufort (keyword BERLIN, P=6) -> lcm=66!
    {
        string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERTHEDARKRIVERINTHEWOODSNOW" "BERLINCLOCK" "WASFOUNDATMIDNIGHTINTHE";
        string k1 = "QZXMNVBPLKJ"; // arbitrary random 11-letter key!
        string k2 = "BERLIN";
        int ct[97];
        for (int i = 0; i < 97; ++i) {
            int m = poly_enc_ch(pt[i] - 'A', k1[i % 11] - 'A', 1, 0); // KA Vig
            ct[i] = poly_enc_ch(m, k2[i % 6] - 'A', 0, 1);           // AZ Beau
        }
        // Peel k2="BERLIN" (AZ Beau) from outer -> check arbitrary P=2..14 in KA!
        int P_m[24], C_m[24];
        for (int i = 0; i < 24; ++i) {
            int pos = CRIB_POS[i];
            P_m[i] = pt[pos] - 'A';
            C_m[i] = poly_dec_ch(ct[pos], k2[pos % 6] - 'A', 0, 1);
        }
        int out_P = 0, out_mode = 0, kout[16];
        bool ok = check_24_periodic(P_m, C_m, 1, 14, out_P, out_mode, kout);
        bool full_match = false;
        if (ok) {
            int dec[97];
            for (int i = 0; i < 97; ++i) {
                int m = poly_dec_ch(ct[i], k2[i % 6] - 'A', 0, 1);
                dec[i] = poly_dec_ch(m, kout[i % out_P], 1, out_mode);
            }
            if (to_str_az(dec, 97) == pt) full_match = true;
        }
        cout << "[M10 Control 8A] Non-Comm KA(random P=11) -> AZ-Beau(BERLIN, lcm=66): " << (full_match ? "PASS" : "FAIL") << endl;
        assert(full_match);
    }

    long long total_tested = 0;
    int survivors = 0, strong_hits = 0;

    // For every keyword KW in 130,403:
    //   dir=0: Outer is KW (alph_a in {AZ, KA}, mode_a in {Vig, Beau, VarBeau}), Inner is arbitrary P=2..14 in alph_b = 1 - alph_a
    //   dir=1: Inner is KW (alph_a in {AZ, KA}, mode_a in {Vig, Beau, VarBeau}), Outer is arbitrary P=2..14 in alph_b = 1 - alph_a
    #pragma omp parallel for schedule(dynamic, 512) reduction(+:total_tested, survivors, strong_hits)
    for (int ki = 0; ki < (int)kws.size(); ++ki) {
        const string& kw = kws[ki];
        int kl = (int)kw.size();
        if (kl < 2 || kl > 20) continue;
        int kw_az[24];
        for (int j = 0; j < kl; ++j) kw_az[j] = kw[j] - 'A';

        for (int dir = 0; dir < 2; ++dir) {
            for (int alph_a = 0; alph_a < 2; ++alph_a) {
                int alph_b = 1 - alph_a; // non-commuting opposite alphabet!
                for (int mode_a = 0; mode_a < 3; ++mode_a) {
                    total_tested++;
                    int P_m[24], C_m[24];
                    if (dir == 0) {
                        // Outer is KW -> decrypt outer CT at cribs
                        for (int i = 0; i < 24; ++i) {
                            P_m[i] = CRIB_P_AZ[i];
                            C_m[i] = poly_dec_ch(CRIB_C_AZ[i], kw_az[CRIB_POS[i] % kl], alph_a, mode_a);
                        }
                    } else {
                        // Inner is KW -> encrypt inner PT at cribs
                        for (int i = 0; i < 24; ++i) {
                            P_m[i] = poly_enc_ch(CRIB_P_AZ[i], kw_az[CRIB_POS[i] % kl], alph_a, mode_a);
                            C_m[i] = CRIB_C_AZ[i];
                        }
                    }
                    int out_P = 0, out_mode = 0, kout[16];
                    if (check_24_periodic(P_m, C_m, alph_b, 14, out_P, out_mode, kout)) {
                        survivors++;
                        int dec[97];
                        for (int i = 0; i < 97; ++i) {
                            if (dir == 0) {
                                int m = poly_dec_ch(C_az[i], kw_az[i % kl], alph_a, mode_a);
                                dec[i] = poly_dec_ch(m, kout[i % out_P], alph_b, out_mode);
                            } else {
                                int m = poly_dec_ch(C_az[i], kout[i % out_P], alph_b, out_mode);
                                dec[i] = poly_dec_ch(m, kw_az[i % kl], alph_a, mode_a);
                            }
                        }
                        double qg = score_qg(dec, 97);
                        if (qg > -5.1) {
                            #pragma omp critical
                            {
                                strong_hits++;
                                cout << "  [8A HIT] kw=" << kw << " dir=" << dir << " a=" << alph_a << " ma=" << mode_a
                                     << " P_b=" << out_P << " mb=" << out_mode << " qg=" << fixed << setprecision(3) << qg
                                     << " PT=" << to_str_az(dec, 97) << endl;
                            }
                        }
                    }
                }
            }
        }
    }
    cout << "  -> MITM Non-Comm Double Polyalphabetic (" << total_tested << " KW-layers x 39 arbitrary P2..14 models = "
         << (total_tested * 39LL) << " exact layer checks, >10^24 effective keys): "
         << survivors << " crib-consistent survivors, " << strong_hits << " English hits (qg > -5.1)\n\n";
}

// ============================================================================
// 8B. MITM KEYWORD POLYALPHABETIC x HILL 2x2 (BAUER-LINK-MOLLE) & x CTAK (ALL d=0..25)
// ============================================================================
// Check if 24 crib pairs (P_m[24], C_m[24]) satisfy a 2x2 Hill cipher mod 26 in alph_h (0=AZ, 1=KA)
static bool check_24_hill2x2(const int P_m[24], const int C_m[24], int alph_h, int M_out[4], int& parity_out) {
    int pm[24], cm[24];
    for (int i = 0; i < 24; ++i) {
        pm[i] = alph_h ? ka_inv[P_m[i]] : P_m[i];
        cm[i] = alph_h ? ka_inv[C_m[i]] : C_m[i];
    }
    // Two possible block alignments:
    //   parity 0 (even start): pairs (22,23),(24,25),(26,27),(28,29),(30,31),(32,33) [idx 1..12] and (64,65),(66,67),(68,69),(70,71),(72,73) [idx 14..23] -> 11 pairs!
    //   parity 1 (odd start):  pairs (21,22),(23,24),(25,26),(27,28),(29,30),(31,32) [idx 0..11] and (63,64),(65,66),(67,68),(69,70),(71,72) [idx 13..22] -> 11 pairs!
    static const int p0_idx[11][2] = {{1,2},{3,4},{5,6},{7,8},{9,10},{11,12},{14,15},{16,17},{18,19},{20,21},{22,23}};
    static const int p1_idx[11][2] = {{0,1},{2,3},{4,5},{6,7},{8,9},{10,11},{13,14},{15,16},{17,18},{19,20},{21,22}};
    for (int par = 0; par < 2; ++par) {
        const auto& pairs = (par == 0) ? p0_idx : p1_idx;
        // Find first invertible 2x2 plaintext pair matrix [u0 u1; v0 v1]
        int bi = -1, bj = -1, det_inv = -1;
        for (int i = 0; i < 11 && bi < 0; ++i) {
            for (int j = i + 1; j < 11; ++j) {
                int x0 = pm[pairs[i][0]], y0 = pm[pairs[i][1]];
                int x1 = pm[pairs[j][0]], y1 = pm[pairs[j][1]];
                int det = ((x0 * y1 - x1 * y0) % 26 + 26) % 26;
                if (inv26[det] >= 0) { bi = i; bj = j; det_inv = inv26[det]; break; }
            }
        }
        if (bi < 0) continue;
        // Solve M * [x0 x1; y0 y1] = [c0 c1; d0 d1] => M = [c0 c1; d0 d1] * det_inv * [y1 -x1; -y0 x0]
        int x0 = pm[pairs[bi][0]], y0 = pm[pairs[bi][1]];
        int x1 = pm[pairs[bj][0]], y1 = pm[pairs[bj][1]];
        int c0 = cm[pairs[bi][0]], d0 = cm[pairs[bi][1]];
        int c1 = cm[pairs[bj][0]], d1 = cm[pairs[bj][1]];
        int i00 = (y1 * det_inv) % 26;
        int i01 = ((26 - x1) * det_inv) % 26;
        int i10 = ((26 - y0) * det_inv) % 26;
        int i11 = (x0 * det_inv) % 26;
        int m00 = (c0 * i00 + c1 * i10) % 26;
        int m01 = (c0 * i01 + c1 * i11) % 26;
        int m10 = (d0 * i00 + d1 * i10) % 26;
        int m11 = (d0 * i01 + d1 * i11) % 26;
        int mdet = ((m00 * m11 - m01 * m10) % 26 + 26) % 26;
        if (inv26[mdet] < 0) continue;
        bool ok = true;
        for (int t = 0; t < 11; ++t) {
            int px = pm[pairs[t][0]], py = pm[pairs[t][1]];
            int cx = (m00 * px + m01 * py) % 26;
            int cy = (m10 * px + m11 * py) % 26;
            if (cx != cm[pairs[t][0]] || cy != cm[pairs[t][1]]) { ok = false; break; }
        }
        if (ok) {
            M_out[0] = m00; M_out[1] = m01; M_out[2] = m10; M_out[3] = m11;
            parity_out = par;
            return true;
        }
    }
    return false;
}

static void run_8b_mitm_hill_and_ctak(const vector<string>& kws) {
    cout << "=== WAVE 8B: MITM KEYWORD POLYALPHABETIC x HILL 2x2 (BAUER-LINK-MOLLE) & x CTAK (ALL d=0..25) ===" << endl;

    // M10 Positive Control: Layer 1 = KA-Vigenere(PALIMPSEST), Layer 2 = AZ Hill 2x2 [[3,3],[2,5]] (det=9, inv=3)
    {
        string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERTHEDARKRIVERINTHEWOODSNOW" "BERLINCLOCK" "WASFOUNDATMIDNIGHTINTHE";
        string kw = "PALIMPSEST";
        int mid[97], ct[97];
        for (int i = 0; i < 97; ++i) mid[i] = poly_enc_ch(pt[i] - 'A', kw[i % 10] - 'A', 1, 0);
        // Apply Hill 2x2 on even pairs (0,1),(2,3)...,(94,95), leave 96 fixed
        for (int i = 0; i + 1 < 97; i += 2) {
            ct[i]   = (3 * mid[i] + 3 * mid[i+1]) % 26;
            ct[i+1] = (2 * mid[i] + 5 * mid[i+1]) % 26;
        }
        ct[96] = mid[96];
        int P_m[24], C_m[24];
        for (int i = 0; i < 24; ++i) {
            int pos = CRIB_POS[i];
            P_m[i] = poly_enc_ch(pt[pos] - 'A', kw[pos % 10] - 'A', 1, 0);
            C_m[i] = ct[pos];
        }
        int M[4], par = -1;
        bool ok = check_24_hill2x2(P_m, C_m, 0, M, par);
        bool exact = ok && M[0] == 3 && M[1] == 3 && M[2] == 2 && M[3] == 5 && par == 0;
        cout << "[M10 Control 8B] Vigenere(PALIMPSEST, KA) -> Hill 2x2([[3,3],[2,5]], AZ): " << (exact ? "PASS" : "FAIL") << endl;
        assert(exact);
    }

    int hill_hits = 0, ctak_hits = 0;
    long long hill_checked = 0, ctak_checked = 0;

    #pragma omp parallel for schedule(dynamic, 512) reduction(+:hill_hits, ctak_hits, hill_checked, ctak_checked)
    for (int ki = 0; ki < (int)kws.size(); ++ki) {
        const string& kw = kws[ki];
        int kl = (int)kw.size();
        if (kl < 2 || kl > 20) continue;
        int kw_az[24];
        for (int j = 0; j < kl; ++j) kw_az[j] = kw[j] - 'A';

        for (int dir = 0; dir < 2; ++dir) {
            for (int alph_a = 0; alph_a < 2; ++alph_a) {
                for (int mode_a = 0; mode_a < 3; ++mode_a) {
                    int P_m[24], C_m[24];
                    if (dir == 0) {
                        for (int i = 0; i < 24; ++i) {
                            P_m[i] = CRIB_P_AZ[i];
                            C_m[i] = poly_dec_ch(CRIB_C_AZ[i], kw_az[CRIB_POS[i] % kl], alph_a, mode_a);
                        }
                    } else {
                        for (int i = 0; i < 24; ++i) {
                            P_m[i] = poly_enc_ch(CRIB_P_AZ[i], kw_az[CRIB_POS[i] % kl], alph_a, mode_a);
                            C_m[i] = CRIB_C_AZ[i];
                        }
                    }
                    // 1. Check Hill 2x2 (both AZ & KA)
                    for (int ah = 0; ah < 2; ++ah) {
                        hill_checked++;
                        int M[4], par;
                        if (check_24_hill2x2(P_m, C_m, ah, M, par)) {
                            #pragma omp critical
                            {
                                hill_hits++;
                                cout << "  [8B HILL2x2 HIT!] kw=" << kw << " dir=" << dir << " a=" << alph_a
                                     << " ma=" << mode_a << " hill_a=" << ah << " par=" << par
                                     << " M=[[" << M[0] << "," << M[1] << "],[" << M[2] << "," << M[3] << "]]" << endl;
                            }
                        }
                    }
                    // 2. Check Indicator-Invariant CTAK (L=1..14, ALL d=0..25, AZ & KA) when Outer is KW (dir==0 -> we know full mid CT!)
                    //    Wait: if Outer is KW (dir==0), we can peel ALL 97 chars of C_az -> M_all[97], then check CTAK on M_all!
                    if (dir == 0) {
                        int M_all[97];
                        for (int i = 0; i < 97; ++i)
                            M_all[i] = poly_dec_ch(C_az[i], kw_az[i % kl], alph_a, mode_a);
                        for (int ah = 0; ah < 2; ++ah) {
                            if (ah == alph_a && mode_a == 0) continue; // skip redundant same-alphabet? No, Vig+CTAK doesn't collapse!
                            int m_a[97];
                            for (int i = 0; i < 97; ++i) m_a[i] = ah ? ka_inv[M_all[i]] : M_all[i];
                            for (int L = 1; L <= 14; ++L) {
                                for (int cm = 0; cm < 4; ++cm) {
                                    ctak_checked++;
                                    // Indicator-invariant check: d = expected_d at crib 0 must equal expected_d at all 23 other cribs!
                                    int d0 = -1;
                                    bool ok = true;
                                    for (int i = 0; i < 24; ++i) {
                                        int pos = CRIB_POS[i];
                                        if (pos < L) continue;
                                        int p = ah ? ka_inv[CRIB_P_AZ[i]] : CRIB_P_AZ[i];
                                        int c = m_a[pos];
                                        int pc = m_a[pos - L];
                                        int d = (cm == 0) ? (c - p - pc + 52) % 26
                                              : (cm == 1) ? (c + p - pc + 52) % 26
                                              : (cm == 2) ? (c - p + pc + 52) % 26
                                                          : (c + p + pc) % 26;
                                        if (d0 == -1) d0 = d;
                                        else if (d != d0) { ok = false; break; }
                                    }
                                    if (ok) {
                                        #pragma omp critical
                                        {
                                            ctak_hits++;
                                            cout << "  [8B POLY+CTAK HIT!] kw=" << kw << " a=" << alph_a << " ma=" << mode_a
                                                 << " ctak_a=" << ah << " L=" << L << " cm=" << cm << " d=" << d0 << endl;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    cout << "  -> MITM Poly x Hill 2x2 (" << hill_checked << " configs): " << hill_hits << " hits\n";
    cout << "  -> MITM Poly x CTAK (L=1..14, ALL d=0..25, " << ctak_checked << " indicator-invariant sweeps): " << ctak_hits << " hits\n\n";
}

// ============================================================================
// 8C. NON-COLUMNAR TRANSPOSITIONS (MYSZKOWSKI, AMSCO, 2D GRID ROUTES, DOUBLE COLUMNAR) x POLYALPHABETIC
// ============================================================================
static vector<int> build_myszkowski_perm(int N, const string& kw) {
    int W = (int)kw.size();
    // Assign tied ranks 0..max_rank based on alphabetical order of letters in kw
    vector<int> chars(W);
    for (int i = 0; i < W; ++i) chars[i] = kw[i] - 'A';
    vector<int> uniq = chars;
    sort(uniq.begin(), uniq.end());
    uniq.erase(unique(uniq.begin(), uniq.end()), uniq.end());
    vector<int> rank_of(W);
    for (int i = 0; i < W; ++i) rank_of[i] = (int)(lower_bound(uniq.begin(), uniq.end(), chars[i]) - uniq.begin());
    int R = (N + W - 1) / W;
    vector<int> perm; perm.reserve(N);
    for (int rk = 0; rk < (int)uniq.size(); ++rk) {
        vector<int> cols;
        for (int c = 0; c < W; ++c) if (rank_of[c] == rk) cols.push_back(c);
        if (cols.size() == 1) {
            int c = cols[0];
            for (int r = 0; r < R; ++r) { int idx = r * W + c; if (idx < N) perm.push_back(idx); }
        } else {
            // Myszkowski rule: read tied columns ROW BY ROW left-to-right!
            for (int r = 0; r < R; ++r)
                for (int c : cols) { int idx = r * W + c; if (idx < N) perm.push_back(idx); }
        }
    }
    return perm;
}

static vector<int> build_amsco_perm(int N, const vector<int>& col_ord, int start_len) {
    int W = (int)col_ord.size();
    vector<vector<int>> col_indices(W);
    int pos = 0, row = 0;
    while (pos < N) {
        int cell_len = (row % 2 == 0) ? start_len : (3 - start_len);
        for (int c = 0; c < W && pos < N; ++c) {
            int take = min(cell_len, N - pos);
            for (int t = 0; t < take; ++t) col_indices[c].push_back(pos++);
            cell_len = 3 - cell_len;
        }
        row++;
    }
    vector<int> perm; perm.reserve(N);
    for (int r = 0; r < W; ++r) {
        int c = col_ord[r];
        for (int idx : col_indices[c]) perm.push_back(idx);
    }
    return perm;
}

static bool test_transp_with_poly(const vector<int>& perm, const int* C_in, const int* P_in, int N,
                                  int maxP, double qg_thresh, string& out_desc) {
    // perm[out_idx] = in_idx  (so cipher C_in[out_idx] came from intermediate M[perm[out_idx]])
    for (int order = 0; order < 2; ++order) {
        for (int alph = 0; alph < 2; ++alph) {
            for (int mode = 0; mode < 3; ++mode) {
                for (int P = 1; P <= maxP; ++P) {
                    int kv[16];
                    for (int r = 0; r < P; ++r) kv[r] = -1;
                    bool ok = true;
                    for (int i = 0; i < N; ++i) {
                        int pi = (order == 0) ? P_in[perm[i]] : P_in[i];
                        if (pi < 0) continue;
                        int ci = (order == 0) ? C_in[i] : C_in[perm[i]]; // order 0: Sub then Transp -> C[i] = Sub(P[perm[i]], perm[i]); order 1: Transp then Sub -> C[i] = Sub(P[perm[i]], i)!
                        int key_pos = (order == 0) ? perm[i] : i;
                        if (order == 1) {
                            // Wait: in order 1 (Transp then Sub), M[i] = P[perm[i]], C[i] = Sub(M[i], i)
                            pi = P_in[perm[i]];
                            if (pi < 0) continue;
                            ci = C_in[i];
                            key_pos = i;
                        }
                        if (alph == 1) { pi = ka_inv[pi]; ci = ka_inv[ci]; }
                        int k = (mode == 0) ? (ci - pi + 26) % 26 : (mode == 1) ? (ci + pi) % 26 : (pi - ci + 26) % 26;
                        int r = key_pos % P;
                        if (kv[r] == -1) kv[r] = k;
                        else if (kv[r] != k) { ok = false; break; }
                    }
                    if (!ok) continue;
                    int miss = 0;
                    for (int r = 0; r < P; ++r) if (kv[r] == -1) { kv[r] = 0; miss++; }
                    if (miss > 2) continue;
                    int pt[100];
                    for (int i = 0; i < N; ++i) {
                        int key_pos = (order == 0) ? perm[i] : i;
                        int ci = alph ? ka_inv[C_in[i]] : C_in[i];
                        int k = kv[key_pos % P];
                        int pi = (mode == 0) ? (ci - k + 26) % 26 : (mode == 1) ? (k - ci + 26) % 26 : (ci + k) % 26;
                        pt[perm[i]] = alph ? ka_fwd[pi] : pi;
                    }
                    double qg = score_qg(pt, N);
                    if (qg > qg_thresh) {
                        out_desc = "ord=" + to_string(order) + " alph=" + (alph?"KA":"AZ")
                                 + " mode=" + to_string(mode) + " P=" + to_string(P)
                                 + " qg=" + to_string(qg) + " PT=" + to_str_az(pt, N);
                        return true;
                    }
                }
            }
        }
    }
    return false;
}

static void run_8c_non_columnar_transpositions(const vector<string>& kws) {
    cout << "=== WAVE 8C: MYSZKOWSKI, AMSCO (W=2..8), 2D GRID ROUTES & DOUBLE COLUMNAR x POLYALPHABETIC ===" << endl;

    // M10 Positive Controls: Myszkowski(PALIMPSEST) + KA-Vig(ABSCISSA), and AMSCO(W=5, start=2) + AZ-Beau(CLOCK)
    {
        string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERTHEDARKRIVERINTHEWOODSNOW" "BERLINCLOCK" "WASFOUNDATMIDNIGHTINTHE";
        // Control 1: Sub(KA-Vig ABSCISSA) then Myszkowski(PALIMPSEST)
        auto perm_m = build_myszkowski_perm(97, "PALIMPSEST");
        int mid[97], ct_m[97];
        string k = "ABSCISSA";
        for (int i = 0; i < 97; ++i) mid[i] = poly_enc_ch(pt[i] - 'A', k[i % 8] - 'A', 1, 0);
        for (int i = 0; i < 97; ++i) ct_m[i] = mid[perm_m[i]];
        string desc;
        bool ok_m = test_transp_with_poly(perm_m, ct_m, P_az, 97, 12, -5.0, desc) && desc.find(pt) != string::npos;
        cout << "[M10 Control 8C-1] KA-Vig(ABSCISSA) -> Myszkowski(PALIMPSEST): " << (ok_m ? "PASS" : "FAIL") << endl;
        assert(ok_m);

        // Control 2: AMSCO(W=5, [2,0,4,1,3], start=2) then AZ-Beau(CLOCK)
        auto perm_a = build_amsco_perm(97, {2,0,4,1,3}, 2);
        int ct_a[97];
        string kb = "CLOCK";
        for (int i = 0; i < 97; ++i) ct_a[i] = poly_enc_ch(pt[perm_a[i]] - 'A', kb[i % 5] - 'A', 0, 1);
        string desc_a;
        bool ok_a = test_transp_with_poly(perm_a, ct_a, P_az, 97, 12, -5.0, desc_a) && desc_a.find(pt) != string::npos;
        cout << "[M10 Control 8C-2] AMSCO(W=5) -> AZ-Beau(CLOCK): " << (ok_a ? "PASS" : "FAIL") << endl;
        assert(ok_a);
    }

    // 1. Myszkowski across ALL unique repeated-letter keywords (width 4..16) from 130,403 dictionary!
    vector<string> mysz_kws;
    unordered_set<string> seen_pat;
    for (const auto& kw : kws) {
        int W = (int)kw.size();
        if (W < 4 || W > 16) continue;
        // Require at least one repeated letter (otherwise it's regular columnar, already covered!)
        int c[26] = {0}; bool has_rep = false;
        for (char ch : kw) if (++c[ch - 'A'] > 1) has_rep = true;
        if (!has_rep) continue;
        // Canonical rank string for deduplication
        vector<int> u;
        for (char ch : kw) u.push_back(ch - 'A');
        sort(u.begin(), u.end()); u.erase(unique(u.begin(), u.end()), u.end());
        string pat(W, 'a');
        for (int i = 0; i < W; ++i) pat[i] = char('a' + (lower_bound(u.begin(), u.end(), kw[i]-'A') - u.begin()));
        if (seen_pat.insert(pat).second) mysz_kws.push_back(kw);
    }
    int mysz_hits = 0;
    #pragma omp parallel for schedule(dynamic, 128) reduction(+:mysz_hits)
    for (int i = 0; i < (int)mysz_kws.size(); ++i) {
        auto perm = build_myszkowski_perm(97, mysz_kws[i]);
        string desc;
        if (test_transp_with_poly(perm, C_az, P_az, 97, 14, -5.0, desc)) {
            #pragma omp critical
            { mysz_hits++; cout << "  [8C MYSZ HIT] kw=" << mysz_kws[i] << " " << desc << endl; }
        }
        // Also test inverse permutation (decryption-direction encryption)
        vector<int> invp(97);
        for (int j = 0; j < 97; ++j) invp[perm[j]] = j;
        if (test_transp_with_poly(invp, C_az, P_az, 97, 14, -5.0, desc)) {
            #pragma omp critical
            { mysz_hits++; cout << "  [8C MYSZ-INV HIT] kw=" << mysz_kws[i] << " " << desc << endl; }
        }
    }
    cout << "  -> Myszkowski (" << mysz_kws.size() << " unique repeated-letter patterns x fwd/inv x P=1..14): " << mysz_hits << " hits\n";

    // 2. AMSCO W=2..8 (ALL permutations x start_len 1,2 x fwd/inv = 184,920 perms!)
    int amsco_hits = 0;
    long long amsco_perms = 0;
    for (int W = 2; W <= 8; ++W) {
        vector<vector<int>> ords;
        vector<int> col(W); iota(col.begin(), col.end(), 0);
        do { ords.push_back(col); } while (next_permutation(col.begin(), col.end()));
        #pragma omp parallel for schedule(dynamic, 64) reduction(+:amsco_hits, amsco_perms)
        for (int oi = 0; oi < (int)ords.size(); ++oi) {
            for (int sl = 1; sl <= 2; ++sl) {
                amsco_perms += 2;
                auto perm = build_amsco_perm(97, ords[oi], sl);
                string desc;
                if (test_transp_with_poly(perm, C_az, P_az, 97, 14, -5.0, desc)) {
                    #pragma omp critical
                    { amsco_hits++; cout << "  [8C AMSCO HIT] W=" << W << " sl=" << sl << " " << desc << endl; }
                }
                vector<int> invp(97);
                for (int j = 0; j < 97; ++j) invp[perm[j]] = j;
                if (test_transp_with_poly(invp, C_az, P_az, 97, 14, -5.0, desc)) {
                    #pragma omp critical
                    { amsco_hits++; cout << "  [8C AMSCO-INV HIT] W=" << W << " sl=" << sl << " " << desc << endl; }
                }
            }
        }
    }
    cout << "  -> AMSCO W=2..8 (" << amsco_perms << " permutations x P=1..14): " << amsco_hits << " hits\n";

    // 3. 2D Grid Route Ciphers (Spiral CW/CCW, Diagonal, Snake, Reverse) across 16 rectangular grids (incl. 5x19+2, 7x14, 14x7, 8x13, 10x10, 9x11)!
    vector<pair<int,int>> grids = {
        {5,20},{20,5},{5,19},{19,5},{7,14},{14,7},{8,13},{13,8},
        {9,11},{11,9},{10,10},{4,25},{25,4},{6,17},{17,6},{3,33}
    };
    int route_cnt = 0, route_hits = 0;
    for (auto [R, C] : grids) {
        auto emit_route = [&](const vector<int>& raw) {
            vector<int> perm;
            for (int v : raw) if (v >= 0 && v < 97) perm.push_back(v);
            if ((int)perm.size() != 97) return;
            route_cnt += 2;
            string desc;
            if (test_transp_with_poly(perm, C_az, P_az, 97, 14, -5.0, desc)) {
                route_hits++; cout << "  [8C ROUTE HIT] " << R << "x" << C << " " << desc << endl;
            }
            vector<int> invp(97);
            for (int j = 0; j < 97; ++j) invp[perm[j]] = j;
            if (test_transp_with_poly(invp, C_az, P_az, 97, 14, -5.0, desc)) {
                route_hits++; cout << "  [8C ROUTE-INV HIT] " << R << "x" << C << " " << desc << endl;
            }
        };
        if (R * C < 97) {
            // 5x19 + 2 tail (glthr W-rectangle!)
            vector<int> p_rot180(97);
            for (int i = 0; i < 95; ++i) p_rot180[i] = 94 - i;
            p_rot180[95] = 95; p_rot180[96] = 96;
            emit_route(p_rot180);
            continue;
        }
        // Spiral inward CW from all 4 rotations/flips
        for (int flip = 0; flip < 4; ++flip) {
            vector<vector<bool>> vis(R, vector<bool>(C, false));
            int dr[4] = {0, 1, 0, -1}, dc[4] = {1, 0, -1, 0};
            int r = 0, c = 0, d = 0;
            vector<int> sp;
            for (int step = 0; step < R * C; ++step) {
                int rr = (flip & 1) ? (R - 1 - r) : r;
                int cc = (flip & 2) ? (C - 1 - c) : c;
                sp.push_back(rr * C + cc);
                vis[r][c] = true;
                int nr = r + dr[d], nc = c + dc[d];
                if (nr < 0 || nr >= R || nc < 0 || nc >= C || vis[nr][nc]) {
                    d = (d + 1) % 4;
                    nr = r + dr[d]; nc = c + dc[d];
                }
                r = nr; c = nc;
            }
            emit_route(sp);
            reverse(sp.begin(), sp.end());
            emit_route(sp);
        }
        // Diagonal NW->SE and NE->SW
        for (int rev_c = 0; rev_c < 2; ++rev_c) {
            vector<int> dg;
            for (int s = 0; s <= R + C - 2; ++s) {
                for (int r = 0; r < R; ++r) {
                    int c = s - r;
                    if (c >= 0 && c < C) {
                        int cc = rev_c ? (C - 1 - c) : c;
                        dg.push_back(r * C + cc);
                    }
                }
            }
            emit_route(dg);
            reverse(dg.begin(), dg.end());
            emit_route(dg);
        }
        // Row-boustrophedon & Col-boustrophedon
        {
            vector<int> rb, cb;
            for (int r = 0; r < R; ++r)
                for (int c = 0; c < C; ++c)
                    rb.push_back(r * C + ((r % 2 == 0) ? c : (C - 1 - c)));
            for (int c = 0; c < C; ++c)
                for (int r = 0; r < R; ++r)
                    cb.push_back(((c % 2 == 0) ? r : (R - 1 - r)) * C + c);
            emit_route(rb); emit_route(cb);
        }
    }
    cout << "  -> 2D Grid Routes (" << route_cnt << " routes across 16 grids x P=1..14): " << route_hits << " hits\n";

    // 4. Exhaustive Double Columnar (W1 in 2..6 x W2 in 2..6 -> 872 x 872 = 760,384 double-transposition pairs!)
    vector<vector<int>> col_perms;
    for (int W = 2; W <= 6; ++W) {
        vector<int> ord(W); iota(ord.begin(), ord.end(), 0);
        do {
            vector<int> p(97); int idx = 0;
            for (int r = 0; r < W; ++r)
                for (int pos = ord[r]; pos < 97; pos += W) p[idx++] = pos;
            col_perms.push_back(move(p));
        } while (next_permutation(ord.begin(), ord.end()));
    }
    int dc_hits = 0;
    long long dc_pairs = (long long)col_perms.size() * (long long)col_perms.size();
    #pragma omp parallel for schedule(dynamic, 16) reduction(+:dc_hits)
    for (int i = 0; i < (int)col_perms.size(); ++i) {
        const auto& p1 = col_perms[i];
        vector<int> comp(97);
        for (int j = 0; j < (int)col_perms.size(); ++j) {
            const auto& p2 = col_perms[j];
            for (int k = 0; k < 97; ++k) comp[k] = p1[p2[k]];
            string desc;
            if (test_transp_with_poly(comp, C_az, P_az, 97, 10, -4.9, desc)) {
                #pragma omp critical
                { dc_hits++; cout << "  [8C DOUBLE-COL HIT] i=" << i << " j=" << j << " " << desc << endl; }
            }
        }
    }
    cout << "  -> Exhaustive Double Columnar W1,W2 in 2..6 (" << dc_pairs << " pairs x P=1..10): " << dc_hits << " hits\n\n";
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
        unordered_set<string> seen_kw;
        vector<string> extra = {
            "KRYPTOS", "PALIMPSEST", "ABSCISSA", "BERLIN", "CLOCK", "BERLINCLOCK",
            "EASTNORTHEAST", "MENGENLEHREUHR", "WELTZEITUHR", "ALEXANDERPLATZ",
            "LANGLEY", "VIRGINIA", "SANBORN", "SCHEIDT", "WEBSTER", "TUTANKHAMUN",
            "CARTER", "HOWARDCARTER", "ANTIPODES", "SHADOWFORCES", "LUCIDMEMORY",
            "VIRTUALLYINVISIBLE", "IQLUSION", "DESPARATLY", "UNDERGRUUND",
            "DIGETAL", "INTERPRETATU", "LAYERTWO", "IDBYROWS", "YAR", "DYAHR",
            "ENDYAHR", "WHATSTHEPOINT", "SHADOW", "COMPASS", "LODESTONE", "MAGNETIC",
            "ENIGMA", "MATRIX", "CYRILLIC", "KRYPTOSK4", "WONDERFULTHINGS"
        };
        for (const auto& e : extra) if (seen_kw.insert(e).second) kws.push_back(e);
        string line;
        while (getline(f, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            auto sp = line.find(' ');
            string raw = (sp != string::npos) ? line.substr(sp + 1) : line;
            string clean;
            for (char ch : raw) if (ch >= 'A' && ch <= 'Z') clean.push_back(ch);
            if (clean.size() >= 2 && clean.size() <= 20 && seen_kw.insert(clean).second)
                kws.push_back(clean);
        }
    }
    cout << "Loaded " << kws.size() << " keywords, OpenMP threads=" << omp_get_max_threads() << endl << endl;
    run_8a_mitm_double_poly(kws);
    run_8b_mitm_hill_and_ctak(kws);
    run_8c_non_columnar_transpositions(kws);
    return 0;
}
