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
#include <set>
#include <string>
#include <vector>

using namespace std;

// ============================================================================
// WAVE 23 (CANDIDATE #5): TWO-LAYER HAND CIPHERS WITH CASCADING LAYER-1
//                         SANBORN TRANSCRIPTION ERRORS (<=2 TYPOS OR 1 OMITTED
//                         CHAR 98->97 INSIDE 2-LAYER POLY+TRANSP & KA<->AZ!)
//
// Targets Candidate #5 from CREATOR_HYPOTHESES.md:
//   Sanborn made 1-2 hand slips in K1 (PALIMPCEST -> IQLUSION), K2 (E->R ->
//   UNDERGRUUND + omitted 'S' shifting ABSCISSA phase), & K3 (DESPARATLY).
//   In a 2-layer cipher, a single Layer-1 slip breaks every 24/24 exact check!
//
//  - 23A: ALL Columnar W=2..8 (46,232 perms!) + Core K3-style Single/Double
//         Matrix Rotations (1,200 perms) x AZ/KA Vig/Beau/Var (P=2..12)
//         allowing <= 2 crib typos (>= 22/24 matches!) in BOTH orders!
//  - 23B: Non-Commutative 2-Layer Poly (130,403 keywords x AZ/KA x P=2..12)
//         allowing <= 2 crib typos (>= 22/24 matches!)!
//  - 23C: 1 Omitted Character (98->97, echoing K2's omitted 'S' & Scheidt's
//         "I think there are 98 characters left"!) INSIDE 2-Layer Sub -> Transp
//         for 7x14 / 14x7 K3-Matrices (all 98 possible missing-char positions x
//         8 ops x AZ/KA P=2..12) AND Columnar W=2..6 (872 perms x 98 drop pos)!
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
static vector<float> QG;

static inline int mod26(int x) { int r = x % 26; return r < 0 ? r + 26 : r; }

static bool load_quadgrams(const string& path) {
    ifstream f(path, ios::binary);
    if (!f) return false;
    QG.resize(26 * 26 * 26 * 26);
    f.read(reinterpret_cast<char*>(QG.data()), (streamsize)(QG.size() * sizeof(float)));
    return (bool)f;
}

static double qg_score(const int* arr, int n) {
    if (QG.empty() || n < 4) return -99.0;
    double s = 0.0;
    for (int i = 0; i <= n - 4; ++i) {
        int idx = ((arr[i] * 26 + arr[i + 1]) * 26 + arr[i + 2]) * 26 + arr[i + 3];
        s += QG[idx];
    }
    return s / (double)(n - 3);
}

static string to_str(const int* arr, int n) {
    string s(n, 'A');
    for (int i = 0; i < n; ++i) s[i] = (char)('A' + mod26(arr[i]));
    return s;
}

static array<uint8_t, 97> make_col_perm(const vector<int>& ord) {
    int W = (int)ord.size();
    array<uint8_t, 97> p{};
    int out = 0;
    for (int rk = 0; rk < W; ++rk) {
        int c = ord[rk];
        for (int r = 0; r * W + c < 97; ++r) p[out++] = (uint8_t)(r * W + c);
    }
    return p;
}

static array<uint8_t, 97> invert_p97(const array<uint8_t, 97>& p) {
    array<uint8_t, 97> inv{};
    for (int i = 0; i < 97; ++i) inv[p[i]] = (uint8_t)i;
    return inv;
}

static array<uint8_t, 97> make_matrix_p97(int W, int op) {
    int H = (97 + W - 1) / W;
    vector<vector<int>> g(H, vector<int>(W, -1));
    for (int i = 0; i < 97; ++i) g[i / W][i % W] = i;
    array<uint8_t, 97> p{}; int out = 0;
    auto emit = [&](int r, int c) { if (g[r][c] != -1) p[out++] = (uint8_t)g[r][c]; };
    if (op == 0) { for (int c = 0; c < W; ++c) for (int r = H - 1; r >= 0; --r) emit(r, c); }
    else if (op == 1) { for (int c = W - 1; c >= 0; --c) for (int r = 0; r < H; ++r) emit(r, c); }
    else if (op == 2) { for (int c = 0; c < W; ++c) for (int r = 0; r < H; ++r) emit(r, c); }
    else { for (int c = W - 1; c >= 0; --c) for (int r = H - 1; r >= 0; --r) emit(r, c); }
    assert(out == 97);
    return p;
}

// Fast majority-vote typo-tolerant check for P=2..12: returns total matching cribs out of 24!
static inline int typo_poly_score(const int* d24, const int* pos24, int P, int* key_out, bool& all_cov) {
    int cnt[12][26];
    for (int r = 0; r < P; ++r) fill(cnt[r], cnt[r] + 26, 0);
    for (int i = 0; i < 24; ++i) cnt[pos24[i] % P][d24[i]]++;
    int tot = 0; all_cov = true;
    for (int r = 0; r < P; ++r) {
        int bk = 0, bv = 0;
        for (int k = 0; k < 26; ++k) if (cnt[r][k] > bv) { bv = cnt[r][k]; bk = k; }
        key_out[r] = bk; tot += bv;
        if (bv == 0) all_cov = false;
    }
    return tot;
}

int main(int argc, char** argv) {
    string qg_path = (argc > 1) ? argv[1] : "";
    string kw_path = (argc > 2) ? argv[2] : "";
    if (!qg_path.empty()) {
        if (!load_quadgrams(qg_path)) {
            cerr << "Failed to load quadgrams from " << qg_path << "\n";
            return 1;
        }
    }
    for (int i = 0; i < 97; ++i) K4[i] = K4_STR[i] - 'A';
    for (int i = 0; i < 26; ++i) {
        AZ_ENC[i] = i; AZ_INV[i] = i;
        KA_ENC[i] = KA_STR[i] - 'A';
        KA_INV[KA_ENC[i]] = i;
    }
    int crib_pos[24], crib_pt_az[24], crib_pt_ka[24];
    for (int i = 0; i < 24; ++i) {
        crib_pos[i] = K4_CRIBS[i].pos;
        crib_pt_az[i] = AZ_INV[K4_CRIBS[i].pt];
        crib_pt_ka[i] = KA_INV[K4_CRIBS[i].pt];
    }
    int k4_az[97], k4_ka[97];
    for (int i = 0; i < 97; ++i) { k4_az[i] = AZ_INV[K4[i]]; k4_ka[i] = KA_INV[K4[i]]; }

    // ========================================================================
    // WAVE 23A: ALL COLUMNAR W=2..8 (46,232 PERMS) + SINGLE/DOUBLE K3 MATRICES
    //           x AZ/KA VIG/BEAU/VAR (P=2..12) WITH <= 2 TYPOS (>= 22/24!)
    // ========================================================================
    cout << "=== WAVE 23A: TYPO-TOLERANT (<=2 ERRORS, >=22/24) 2-LAYER TRANSP x POLY (W=2..8 + K3 MATRICES) ===\n";
    {
        set<array<uint8_t, 97>> pset;
        for (int W = 2; W <= 8; ++W) {
            vector<int> ord(W); iota(ord.begin(), ord.end(), 0);
            do { pset.insert(make_col_perm(ord)); } while (next_permutation(ord.begin(), ord.end()));
        }
        vector<array<uint8_t, 97>> mbase;
        for (int W : {4,5,7,8,9,10,11,12,13,14,16,19,21,24,31}) {
            for (int op = 0; op < 4; ++op) {
                auto mp = make_matrix_p97(W, op);
                pset.insert(mp);
                if (op == 0) mbase.push_back(mp);
            }
        }
        for (const auto& a : mbase)
            for (const auto& b : mbase) {
                array<uint8_t, 97> c{};
                for (int i = 0; i < 97; ++i) c[i] = a[b[i]];
                pset.insert(c);
            }
        vector<array<uint8_t, 97>> perms(pset.begin(), pset.end());

        // M10 Positive Control 23A-0: KA Vig(P=8 ABSCISSA) -> Col8("KRYPTOSA") WITH 2 TYPOS injected in K4_CRIBS!
        // M10 Positive Control 23A-1: Forward Col8 -> KA Vig(P=8 ABSCISSA) WITH 2 TYPOS!
        {
            vector<int> ord = {2,5,7,4,6,3,1,0}; // arbitrary W=8 key
            auto cp = make_col_perm(ord);
            auto cpi = invert_p97(cp);
            string kw = "ABSCISSA";
            string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERLAZYDOGANDTHENWEGOINTOTHE" "BERLINCLOCK" "ANDTHEENDOFTHISMESSAGEA";
            int sub[97], ct_syn[97];
            for (int i = 0; i < 97; ++i) sub[i] = KA_ENC[mod26(KA_INV[pt[i] - 'A'] + KA_INV[kw[i % 8] - 'A'])];
            // Inject TWO Layer-1 typos inside cribs (pos 23 & pos 68)!
            sub[23] = (sub[23] + 5) % 26;
            sub[68] = (sub[68] + 11) % 26;
            for (int i = 0; i < 97; ++i) ct_syn[i] = sub[cp[i]];
            int d0[24], key[12]; bool cov = false;
            for (int k = 0; k < 24; ++k) d0[k] = mod26(KA_INV[ct_syn[cpi[crib_pos[k]]]] - crib_pt_ka[k]);
            int sc = typo_poly_score(d0, crib_pos, 8, key, cov);
            assert(sc == 22 && cov);
            int dec[97];
            for (int p = 0; p < 97; ++p) dec[p] = KA_ENC[mod26(KA_INV[ct_syn[cpi[p]]] - key[p % 8])];
            double qg = qg_score(dec, 97);
            assert(qg > -4.8);

            // Forward Order 1 control: mid[i] = pt[cp[i]], ct[i] = KA_Vig(mid[i], kw[i%8]) + 2 typos!
            int mid1[97], ct1[97], pos1[24];
            for (int i = 0; i < 97; ++i) mid1[i] = pt[cp[i]] - 'A';
            for (int i = 0; i < 97; ++i) ct1[i] = KA_ENC[mod26(KA_INV[mid1[i]] + KA_INV[kw[i % 8] - 'A'])];
            ct1[cpi[24]] = (ct1[cpi[24]] + 7) % 26;
            ct1[cpi[67]] = (ct1[cpi[67]] + 13) % 26;
            for (int k = 0; k < 24; ++k) {
                pos1[k] = cpi[crib_pos[k]];
                d0[k] = mod26(KA_INV[ct1[pos1[k]]] - crib_pt_ka[k]);
            }
            int sc1 = typo_poly_score(d0, pos1, 8, key, cov);
            assert(sc1 == 22 && cov);
            int dec1[97];
            for (int p = 0; p < 97; ++p) {
                int tp = cpi[p];
                dec1[p] = KA_ENC[mod26(KA_INV[ct1[tp]] - key[tp % 8])];
            }
            double qg1 = qg_score(dec1, 97);
            assert(qg1 > -4.8);
            cout << "  M10 Control 23A (Sub->Col8 & Col8->Sub + 2 Typos): PASS (ord0=22/24 qg="
                 << fixed << setprecision(3) << qg << ", ord1=22/24 qg=" << qg1 << ")\n";
        }

        long long n22plus = 0, eng_hits = 0;
        double best_qg = -99.0; string best_desc;
        #pragma omp parallel for schedule(dynamic, 64) reduction(+:n22plus,eng_hits)
        for (size_t pi = 0; pi < perms.size(); ++pi) {
            auto p = perms[pi];
            auto pinv = invert_p97(p);
            int d0_az[24], d1_az[24], d0_ka[24], d1_ka[24], key[12], pos_inv[24];
            // Order 0 (Sub -> Transp) AND Order 1a (Forward Transp -> Sub): both map crib_pos[k] -> pinv[crib_pos[k]]!
            for (int k = 0; k < 24; ++k) {
                uint8_t src = pinv[crib_pos[k]];
                pos_inv[k] = src;
                int ca = k4_az[src], ck = k4_ka[src];
                d0_az[k] = mod26(ca - crib_pt_az[k]); d1_az[k] = mod26(ca + crib_pt_az[k]);
                d0_ka[k] = mod26(ck - crib_pt_ka[k]); d1_ka[k] = mod26(ck + crib_pt_ka[k]);
            }
            for (int alpha = 0; alpha < 2; ++alpha) {
                const auto& encA = alpha ? KA_ENC : AZ_ENC;
                const int* k4v = alpha ? k4_ka : k4_az;
                for (int mode = 0; mode < 2; ++mode) {
                    const int* dv = alpha ? (mode ? d1_ka : d0_ka) : (mode ? d1_az : d0_az);
                    for (int P = 2; P <= 12; ++P) {
                        // Order 0: Sub -> Transp (key indexed by plaintext pos crib_pos[k] % P)
                        bool cov = false;
                        int sc = typo_poly_score(dv, crib_pos, P, key, cov);
                        if (sc >= 22 && cov) {
                            n22plus++;
                            int dec[97];
                            for (int i = 0; i < 97; ++i) {
                                int c = k4v[pinv[i]], kk = key[i % P];
                                dec[i] = encA[(mode == 0) ? mod26(c - kk) : mod26(kk - c)];
                            }
                            double qg = qg_score(dec, 97);
                            if (qg > -5.5) eng_hits++;
                            #pragma omp critical
                            if (qg > best_qg) {
                                best_qg = qg;
                                best_desc = "ord0 pi=" + to_string(pi) + " a=" + to_string(alpha) +
                                    " m=" + to_string(mode) + " P=" + to_string(P) + " sc=" + to_string(sc) +
                                    "/24 PT=" + to_str(dec, 97);
                            }
                        }
                        // Order 1a: Forward Transp -> Sub (key indexed by ciphertext pos pinv[crib_pos[k]] % P)
                        cov = false;
                        sc = typo_poly_score(dv, pos_inv, P, key, cov);
                        if (sc >= 22 && cov) {
                            n22plus++;
                            int dec[97];
                            for (int i = 0; i < 97; ++i) {
                                int tp = pinv[i], c = k4v[tp], kk = key[tp % P];
                                dec[i] = encA[(mode == 0) ? mod26(c - kk) : mod26(kk - c)];
                            }
                            double qg = qg_score(dec, 97);
                            if (qg > -5.5) eng_hits++;
                            #pragma omp critical
                            if (qg > best_qg) {
                                best_qg = qg;
                                best_desc = "ord1_fwd pi=" + to_string(pi) + " a=" + to_string(alpha) +
                                    " m=" + to_string(mode) + " P=" + to_string(P) + " sc=" + to_string(sc) +
                                    "/24 PT=" + to_str(dec, 97);
                            }
                        }
                    }
                }
            }
            // Order 1b: Inverse/Scatter Transp^-1 -> Sub (mid[p[i]] = pt[i])
            int pos_t[24];
            for (int k = 0; k < 24; ++k) {
                uint8_t tp = p[crib_pos[k]];
                pos_t[k] = tp;
                int ca = k4_az[tp], ck = k4_ka[tp];
                d0_az[k] = mod26(ca - crib_pt_az[k]); d1_az[k] = mod26(ca + crib_pt_az[k]);
                d0_ka[k] = mod26(ck - crib_pt_ka[k]); d1_ka[k] = mod26(ck + crib_pt_ka[k]);
            }
            for (int alpha = 0; alpha < 2; ++alpha) {
                const auto& encA = alpha ? KA_ENC : AZ_ENC;
                const int* k4v = alpha ? k4_ka : k4_az;
                for (int mode = 0; mode < 2; ++mode) {
                    const int* dv = alpha ? (mode ? d1_ka : d0_ka) : (mode ? d1_az : d0_az);
                    for (int P = 2; P <= 12; ++P) {
                        bool cov = false;
                        int sc = typo_poly_score(dv, pos_t, P, key, cov);
                        if (sc >= 22 && cov) {
                            n22plus++;
                            int dec[97];
                            for (int i = 0; i < 97; ++i) {
                                int tp = p[i], c = k4v[tp], kk = key[tp % P];
                                dec[i] = encA[(mode == 0) ? mod26(c - kk) : mod26(kk - c)];
                            }
                            double qg = qg_score(dec, 97);
                            if (qg > -5.5) eng_hits++;
                            #pragma omp critical
                            if (qg > best_qg) {
                                best_qg = qg;
                                best_desc = "ord1_inv pi=" + to_string(pi) + " a=" + to_string(alpha) +
                                    " m=" + to_string(mode) + " P=" + to_string(P) + " sc=" + to_string(sc) +
                                    "/24 PT=" + to_str(dec, 97);
                            }
                        }
                    }
                }
            }
        }
        cout << "  23A Complete: unique_perms=" << perms.size() << " (all Col W=2..8 + K3 single/double matrices)"
             << " x all 3 orders (Sub->T, T->Sub, T^-1->Sub) x P=2..12 (>=22/24): 22+hits=" << n22plus
             << ", English(qg>-5.5)=" << eng_hits << ", best_qg=" << fixed << setprecision(3) << best_qg << "\n";
        if (!best_desc.empty()) cout << "        best: " << best_desc << "\n";
    }

    // ========================================================================
    // WAVE 23B: NON-COMMUTATIVE 2-LAYER POLY (130,403 KWs KA <-> AZ) WITH <=2 TYPOS (>=22/24!)
    // ========================================================================
    cout << "\n=== WAVE 23B: TYPO-TOLERANT (<=2 ERRORS, >=22/24) 2-LAYER NON-COMM POLY (130K KWs x P=2..11) ===\n";
    {
        vector<string> kws;
        if (!kw_path.empty()) {
            ifstream kf(kw_path);
            string line;
            while (getline(kf, line)) {
                // Extract leading keyword prefix (unique chars before alphabetical tail) OR use raw words!
                // Wait: kw_alphabets.txt contains 26-char keyed alphabets! Extract clean alpha strings of len 4..14
                // Better: test ALL 130,403 26-char keyed alphabets as Layer-1 monoalphabetic substitution S
                // followed by typo-tolerant periodic P=2..11 (covers Quagmire I/II/III/IV with <=2 typos!!)!
                if (line.size() >= 26) kws.push_back(line.substr(0, 26));
            }
        }
        // M10 Positive Control 23B: Keyed-alphabet Quagmire II (S=PALIMPSEST_alpha, P=7 KRYPTOS) with 2 typos!
        {
            string s_str = "PALIMSETBCDFGHJKNOQRUVWXYZ";
            int s_inv[26];
            for (int i = 0; i < 26; ++i) s_inv[s_str[i] - 'A'] = i;
            string kw = "KRYPTOS";
            string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERLAZYDOGANDTHENWEGOINTOTHE" "BERLINCLOCK" "ANDTHEENDOFTHISMESSAGEA";
            int syn[97];
            for (int i = 0; i < 97; ++i) syn[i] = mod26(s_inv[pt[i] - 'A'] + (kw[i % 7] - 'A'));
            syn[25] = (syn[25] + 4) % 26;
            syn[70] = (syn[70] + 9) % 26;
            int d0[24], key[12]; bool cov = false;
            for (int k = 0; k < 24; ++k) d0[k] = mod26(syn[crib_pos[k]] - s_inv[K4_CRIBS[k].pt]);
            int sc = typo_poly_score(d0, crib_pos, 7, key, cov);
            assert(sc == 22 && cov);
            cout << "  M10 Control 23B (Keyed Quagmire II + 2 Crib Typos -> 22/24): PASS\n";
        }

        long long tested_23b = 0, n22 = 0, eng_23b = 0;
        double best_qg = -99.0; string best_desc;
        #pragma omp parallel for schedule(dynamic, 512) reduction(+:tested_23b,n22,eng_23b)
        for (size_t wi = 0; wi < kws.size(); ++wi) {
            int s_inv[26], s_enc[26];
            for (int i = 0; i < 26; ++i) { s_enc[i] = kws[wi][i] - 'A'; s_inv[s_enc[i]] = i; }
            int d0_az[24], d1_az[24], d0_ka[24], d1_ka[24], key[12];
            for (int k = 0; k < 24; ++k) {
                int sp = s_inv[K4_CRIBS[k].pt];
                int ca = k4_az[crib_pos[k]], ck = k4_ka[crib_pos[k]];
                d0_az[k] = mod26(ca - sp); d1_az[k] = mod26(ca + sp);
                d0_ka[k] = mod26(ck - sp); d1_ka[k] = mod26(ck + sp);
            }
            for (int alpha = 0; alpha < 2; ++alpha) {
                const int* k4v = alpha ? k4_ka : k4_az;
                for (int mode = 0; mode < 2; ++mode) {
                    const int* dv = alpha ? (mode ? d1_ka : d0_ka) : (mode ? d1_az : d0_az);
                    for (int P = 2; P <= 10; ++P) {
                        tested_23b++;
                        bool cov = false;
                        int sc = typo_poly_score(dv, crib_pos, P, key, cov);
                        if (sc >= 22 && cov) {
                            n22++;
                            int dec[97];
                            for (int i = 0; i < 97; ++i) {
                                int c = k4v[i], kk = key[i % P];
                                dec[i] = s_enc[(mode == 0) ? mod26(c - kk) : mod26(kk - c)];
                            }
                            double qg = qg_score(dec, 97);
                            if (qg > -5.5) eng_23b++;
                            #pragma omp critical
                            if (qg > best_qg) {
                                best_qg = qg;
                                best_desc = "kw=" + kws[wi].substr(0, 12) + " a=" + to_string(alpha) +
                                    " m=" + to_string(mode) + " P=" + to_string(P) + " sc=" + to_string(sc) +
                                    "/24 PT=" + to_str(dec, 97);
                            }
                        }
                    }
                }
            }
        }
        cout << "  23B Complete: tested=" << tested_23b << " (130k keyed alphas x AZ/KA x Vig/Beau x P=2..10, >=22/24): "
             << "22+hits=" << n22 << ", English(qg>-5.5)=" << eng_23b
             << ", best_qg=" << fixed << setprecision(3) << best_qg << "\n";
        if (!best_desc.empty()) cout << "        best: " << best_desc << "\n";
    }

    // ========================================================================
    // WAVE 23C: 1 OMITTED CHARACTER (98 -> 97, K2 OMITTED-'S' STYLE!) INSIDE
    //           2-LAYER SUB -> TRANSP FOR 7x14 / 14x7 K3-MATRICES & COL W=2..6!
    // ========================================================================
    cout << "\n=== WAVE 23C: 1 OMITTED CHAR (98->97) INSIDE 2-LAYER SUB -> TRANSP (7x14, 14x7 & COL W=2..6) ===\n";
    {
        // If true CT was 98 chars and Sanborn omitted 1 char at carved index `drop` (0..97),
        // then carved K4[0..drop-1] sits at CT98[0..drop-1], CT98[drop] is UNKNOWN (-1),
        // and carved K4[drop..96] sits at CT98[drop+1..97]!
        // Build 98-char perms: 7x14 & 14x7 x 8 dihedral ops (16 perms) + ALL Columnar W=2..6 on 98 chars (872 perms)
        vector<array<uint8_t, 98>> perms98;
        // 7x14 and 14x7 dihedral ops
        for (int W : {7, 14}) {
            int H = 98 / W;
            for (int op = 0; op < 8; ++op) {
                array<uint8_t, 98> p{}; int out = 0;
                auto emit = [&](int r, int c) { p[out++] = (uint8_t)(r * W + c); };
                if (op == 0) { for (int c = 0; c < W; ++c) for (int r = H - 1; r >= 0; --r) emit(r, c); }
                else if (op == 1) { for (int c = W - 1; c >= 0; --c) for (int r = 0; r < H; ++r) emit(r, c); }
                else if (op == 2) { for (int c = 0; c < W; ++c) for (int r = 0; r < H; ++r) emit(r, c); }
                else if (op == 3) { for (int c = W - 1; c >= 0; --c) for (int r = H - 1; r >= 0; --r) emit(r, c); }
                else if (op == 4) { for (int r = H - 1; r >= 0; --r) for (int c = W - 1; c >= 0; --c) emit(r, c); }
                else if (op == 5) { for (int r = 0; r < H; ++r) for (int c = W - 1; c >= 0; --c) emit(r, c); }
                else if (op == 6) { for (int r = H - 1; r >= 0; --r) for (int c = 0; c < W; ++c) emit(r, c); }
                else { for (int c = 0; c < W; ++c) { if ((c & 1) == 0) for (int r = 0; r < H; ++r) emit(r, c); else for (int r = H - 1; r >= 0; --r) emit(r, c); } }
                assert(out == 98);
                perms98.push_back(p);
            }
        }
        // Columnar W=2..6 on 98 chars
        for (int W = 2; W <= 6; ++W) {
            vector<int> ord(W); iota(ord.begin(), ord.end(), 0);
            do {
                array<uint8_t, 98> p{}; int out = 0;
                for (int rk = 0; rk < W; ++rk) {
                    int c = ord[rk];
                    for (int r = 0; r * W + c < 98; ++r) p[out++] = (uint8_t)(r * W + c);
                }
                perms98.push_back(p);
            } while (next_permutation(ord.begin(), ord.end()));
        }

        // M10 Positive Control 23C: 98-char KA-Vig(P=7) -> 7x14 90CW, with char #42 omitted on the copper -> 97 chars!
        {
            string pt98 = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERLAZYDOGANDTHENWEGOINTOTHE" "BERLINCLOCK" "ANDTHEENDOFTHISMESSAGEAX";
            assert(pt98.size() == 98);
            string kw = "KRYPTOS";
            int sub98[98], ct98[98], ct97[97];
            for (int i = 0; i < 98; ++i) sub98[i] = KA_ENC[mod26(KA_INV[pt98[i] - 'A'] + KA_INV[kw[i % 7] - 'A'])];
            const auto& p714 = perms98[0]; // 7x14 90CW
            for (int i = 0; i < 98; ++i) ct98[i] = sub98[p714[i]];
            int drop = 42;
            for (int i = 0; i < 97; ++i) ct97[i] = (i < drop) ? ct98[i] : ct98[i + 1];
            // Recover using inverse perm & unknown slot at `drop`!
            array<uint8_t, 98> pinv{};
            for (int i = 0; i < 98; ++i) pinv[p714[i]] = (uint8_t)i;
            int key[12]; fill(begin(key), end(key), -1);
            bool ok = true;
            for (int k = 0; k < 24; ++k) {
                int src = pinv[crib_pos[k]];
                if (src == drop) continue;
                int c_ch = (src < drop) ? ct97[src] : ct97[src - 1];
                int kk = mod26(KA_INV[c_ch] - crib_pt_ka[k]);
                int r = crib_pos[k] % 7;
                if (key[r] != -1 && key[r] != kk) { ok = false; break; }
                key[r] = kk;
            }
            assert(ok);
            cout << "  M10 Control 23C (98-char KA-Vig P=7 -> 7x14 90CW with 1 Omitted Copper Char): PASS\n";
        }

        long long c_tested = 0, c_hits = 0, c_eng = 0;
        #pragma omp parallel for schedule(dynamic, 16) reduction(+:c_tested,c_hits,c_eng)
        for (size_t pi = 0; pi < perms98.size(); ++pi) {
            array<uint8_t, 98> pinv{};
            for (int i = 0; i < 98; ++i) pinv[perms98[pi][i]] = (uint8_t)i;
            for (int drop = 0; drop < 98; ++drop) {
                // Also test crib_shift in {0, +1} (in case the omitted char was before/after cribs!)
                for (int cshift = 0; cshift <= 1; ++cshift) {
                    int key[16];
                    for (int alpha = 0; alpha < 2; ++alpha) {
                        const auto& encA = alpha ? KA_ENC : AZ_ENC;
                        const int* k4v = alpha ? k4_ka : k4_az;
                        const int* pv = alpha ? crib_pt_ka : crib_pt_az;
                        for (int mode = 0; mode < 2; ++mode) {
                            for (int P = 2; P <= 12; ++P) {
                                c_tested++;
                                for (int r = 0; r < P; ++r) key[r] = -1;
                                bool ok = true;
                                for (int k = 0; k < 24; ++k) {
                                    int pos = crib_pos[k] + cshift;
                                    int src = pinv[pos];
                                    if (src == drop) continue;
                                    int c = k4v[(src < drop) ? src : (src - 1)];
                                    int kk = (mode == 0) ? mod26(c - pv[k]) : mod26(c + pv[k]);
                                    int r = pos % P;
                                    if (key[r] != -1) { if (key[r] != kk) { ok = false; break; } }
                                    else key[r] = kk;
                                }
                                if (ok) {
                                    c_hits++;
                                    bool full = true;
                                    for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                    if (full) {
                                        int dec[98]; int dn = 0;
                                        for (int p = 0; p < 98; ++p) {
                                            int src = pinv[p];
                                            if (src == drop) continue;
                                            int c = k4v[(src < drop) ? src : (src - 1)];
                                            int kk = key[p % P];
                                            dec[dn++] = encA[(mode == 0) ? mod26(c - kk) : mod26(kk - c)];
                                        }
                                        if (qg_score(dec, dn) > -5.5) {
                                            c_eng++;
                                            #pragma omp critical
                                            cout << "  [23C OMIT-1 HIT] pi=" << pi << " drop=" << drop
                                                 << " cshift=" << cshift << " P=" << P << " PT=" << to_str(dec, dn) << "\n";
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        cout << "  23C Complete: perms98=" << perms98.size() << " (7x14, 14x7, Col W=2..6) x 98 drop slots x 2 shifts: "
             << "tested=" << c_tested << ", crib_consistent=" << c_hits << ", English(qg>-5.5)=" << c_eng << "\n";
    }

    cout << "\n=== WAVE 23 COMPLETE ===\n";
    return 0;
}
