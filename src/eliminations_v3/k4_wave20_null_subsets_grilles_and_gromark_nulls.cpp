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
// WAVE 20 (CANDIDATE #2): PHYSICAL STENCIL / CARDAN GRILLE / ALL 4,095 NON-CRIB
//                         NULL-LETTER SUBSETS + PERIODIC STENCILS + ARBITRARY
//                         INTER-CRIB NULLS x GROMARK / PROGRESSIVE / AUTOKEY!
//
// Targets Candidate #2 from CREATOR_HYPOTHESES.md:
//   IMG_1236 ("encrypted message is included within set of modern day font
//   characters. Could be done to shade an area"), IMG_1555 ("Code Breaker" /
//   "Coded" overlay sheets), & IMG_1221 (transparency over KA tableau).
//
//  - 20A: Exhaustive ALL 2^12 - 1 = 4,095 subsets of the 12 ciphertext letters
//         {A,B,C,D,E,H,I,J,O,U,W,X} that NEVER occur in the 24 crib slots!
//         Removing any subset shrinks 97 -> N_clean while preserving 100% of
//         all 24 crib letters. Tested against:
//           * AZ/KA Vig/Beau/Var (P=1..16) + Autokey (L=1..14) + Exact 26! (P<=10)
//           * K3-style rectangular matrix rotations (all divisors W of N_clean)
//           * Columnar W=2..6 (872 perms) on every composite N_clean (e.g. 72..96)!
//  - 20B: ALL crib-preserving periodic Cardan Grille / Stencil masks (M=2..31)
//         & sculpture K1/K2/K3-aligned character masks x AZ/KA, Exact 26!,
//         Autokey, & rectangular matrix rotations!
//  - 20C: Arbitrary inter-crib nulls (n1 in 0..21 before crib1, n2 in 0..29
//         between crib1 & crib2 -> 660 null placements!) x:
//           * Base-10 5-digit Gromark (ALL 10^5 primers x AZ/KA x Vig/Beau/Var
//             AND Exact 26! arbitrary S(P)!)
//           * Progressive Keys (AZ/KA, P=1..14, step=1..25)
//           * PTAK Autokey (L=1..12, AZ/KA)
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

static double calc_ic(const int* arr, int n) {
    if (n < 2) return 0.0;
    int cnt[26] = {};
    for (int i = 0; i < n; ++i) if (arr[i] >= 0 && arr[i] < 26) cnt[arr[i]]++;
    double num = 0.0;
    for (int c = 0; c < 26; ++c) num += cnt[c] * (cnt[c] - 1);
    return num / (double)(n * (n - 1));
}

static string to_str(const int* arr, int n) {
    string s(n, 'A');
    for (int i = 0; i < n; ++i) s[i] = (char)('A' + mod26(arr[i]));
    return s;
}

static bool check_poly(const vector<int>& ct, const vector<CribPt>& cribs,
                       const array<int, 26>& inv_a, int P, int mode, int* key_out) {
    for (int r = 0; r < P; ++r) key_out[r] = -1;
    for (auto& cp : cribs) {
        int c = inv_a[ct[cp.pos]], p = inv_a[cp.pt];
        int k = (mode == 0) ? mod26(c - p) : (mode == 1 ? mod26(c + p) : mod26(p - c));
        int r = cp.pos % P;
        if (key_out[r] != -1 && key_out[r] != k) return false;
        key_out[r] = k;
    }
    return true;
}

static bool exact_26fact_periodic(const vector<int>& ct, const vector<CribPt>& cribs,
                                  const array<int, 26>& inv_c, int P, int mode, double& out_ic) {
    struct Edge { int to; int val; };
    vector<vector<Edge>> adjL(26), adjR(P);
    for (auto& cp : cribs) {
        int r = cp.pos % P;
        adjL[cp.pt].push_back({r, inv_c[ct[cp.pos]]});
        adjR[r].push_back({cp.pt, inv_c[ct[cp.pos]]});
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
            int n = (int)ct.size();
            vector<int> dec(n);
            for (int i = 0; i < n; ++i) {
                int u = inv_c[ct[i]];
                dec[i] = (mode == 0) ? mod26(u - valR[i % P]) : mod26(valR[i % P] - u);
            }
            out_ic = calc_ic(dec.data(), n);
        }
    }
    return true;
}

static bool check_autokey(const vector<int>& ct, const vector<CribPt>& cribs,
                          const array<int, 26>& inv_a, int L, int mode, bool is_ctak) {
    int n = (int)ct.size();
    vector<int> kpt(n, -1);
    for (auto& cp : cribs) kpt[cp.pos] = cp.pt;
    int chk = 0;
    for (auto& cp : cribs) {
        if (cp.pos < L) continue;
        int prev = is_ctak ? ct[cp.pos - L] : kpt[cp.pos - L];
        if (prev == -1) continue;
        chk++;
        int k = inv_a[prev], p = inv_a[cp.pt];
        int c_exp = (mode == 0) ? mod26(p + k) : (mode == 1 ? mod26(k - p) : mod26(p - k));
        if (inv_a[ct[cp.pos]] != c_exp) return false;
    }
    return chk >= 8;
}

// Matrix rotation perm for exact N-char rectangle of width W (op in 0..7)
static vector<int> make_rect_perm(int N, int W, int op) {
    int H = (N + W - 1) / W;
    vector<vector<int>> g(H, vector<int>(W, -1));
    for (int i = 0; i < N; ++i) g[i / W][i % W] = i;
    vector<int> perm; perm.reserve(N);
    auto emit = [&](int r, int c) { if (g[r][c] != -1) perm.push_back(g[r][c]); };
    switch (op) {
        case 0: for (int c = 0; c < W; ++c) for (int r = H - 1; r >= 0; --r) emit(r, c); break;
        case 1: for (int c = W - 1; c >= 0; --c) for (int r = 0; r < H; --r) { if (r < 0) break; emit(r, c); } break;
        case 2: for (int c = 0; c < W; ++c) for (int r = 0; r < H; ++r) emit(r, c); break;
        case 3: for (int c = W - 1; c >= 0; --c) for (int r = H - 1; r >= 0; --r) emit(r, c); break;
        case 4: for (int r = H - 1; r >= 0; --r) for (int c = W - 1; c >= 0; --c) emit(r, c); break;
        case 5: for (int r = 0; r < H; ++r) for (int c = W - 1; c >= 0; --c) emit(r, c); break;
        case 6: for (int r = H - 1; r >= 0; --r) for (int c = 0; c < W; ++c) emit(r, c); break;
        case 7: for (int c = 0; c < W; ++c) {
                    if ((c & 1) == 0) { for (int r = 0; r < H; ++r) emit(r, c); }
                    else              { for (int r = H - 1; r >= 0; --r) emit(r, c); }
                } break;
    }
    if (op == 1) { // fix loop above cleanly: 90 deg CCW = cols R->L, rows T->B
        perm.clear();
        for (int c = W - 1; c >= 0; --c) for (int r = 0; r < H; ++r) emit(r, c);
    }
    assert((int)perm.size() == N);
    return perm;
}

static vector<int> invert_vec(const vector<int>& p) {
    vector<int> inv(p.size());
    for (size_t i = 0; i < p.size(); ++i) inv[p[i]] = (int)i;
    return inv;
}

int main(int argc, char** argv) {
    string qg_path = (argc > 1) ? argv[1] : "";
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

    // Verify exact 12 non-crib ciphertext letters!
    bool in_crib_ct[26] = {};
    for (auto& cp : K4_CRIBS) in_crib_ct[K4[cp.pos]] = true;
    vector<int> non_crib_letters;
    for (int c = 0; c < 26; ++c) if (!in_crib_ct[c]) non_crib_letters.push_back(c);
    assert(non_crib_letters.size() == 12);

    // Pre-generate columnar orderings W=2..6 (872 orders)
    vector<vector<int>> col_orders;
    for (int W = 2; W <= 6; ++W) {
        vector<int> ord(W); iota(ord.begin(), ord.end(), 0);
        do { col_orders.push_back(ord); } while (next_permutation(ord.begin(), ord.end()));
    }
    assert(col_orders.size() == 872);

    // ========================================================================
    // WAVE 20A: ALL 4,095 NON-CRIB NULL-LETTER SUBSETS ({A,B,C,D,E,H,I,J,O,U,W,X})
    //           x AZ/KA Poly (P=1..16), Autokey (L=1..14), Exact 26! (P<=10),
    //           K3-Style Rectangular Rotations, & Columnar W=2..6 (872 perms)!
    // ========================================================================
    cout << "=== WAVE 20A: ALL 4,095 NON-CRIB NULL-LETTER SUBSETS (12 SHADING LETTERS) ===\n";
    cout << "  Non-crib K4 ciphertext letters (12): ";
    for (int c : non_crib_letters) cout << (char)('A' + c);
    cout << "\n";
    {
        // M10 Positive Control 20A: Real 84-char KA-Vig(P=7 KRYPTOS) -> 7x12 Matrix 90CW + 13 'W'/'X' nulls -> 97 chars!
        {
            string pt84 = "THEQUICKBROWNFOXJ" "EASTNORTHEAST" "OVERLAZYDOGANDTHENWEGOIN" "BERLINCLOCK" "ANDTHEENDOFTHISCODE";
            assert(pt84.size() == 84);
            string kw = "KRYPTOS";
            vector<int> sub84(84);
            for (int i = 0; i < 84; ++i) sub84[i] = KA_ENC[mod26(KA_INV[pt84[i] - 'A'] + KA_INV[kw[i % 7] - 'A'])];
            // Pick a null letter that does not appear in sub84[17..29] or sub84[54..64]
            bool used_c[26] = {};
            for (int i = 17; i < 30; ++i) used_c[sub84[i]] = true;
            for (int i = 54; i < 65; ++i) used_c[sub84[i]] = true;
            int null_ch = -1;
            for (int c = 0; c < 26; ++c) if (!used_c[c]) { null_ch = c; break; }
            assert(null_ch != -1);
            int safe_ch = (null_ch + 1) % 26;
            for (int i = 0; i < 84; ++i) if (sub84[i] == null_ch) sub84[i] = safe_ch;
            vector<int> ct97;
            for (int i = 0; i < 4; ++i) ct97.push_back(null_ch);
            for (int i = 0; i < 30; ++i) ct97.push_back(sub84[i]);       // 4..33 -> EASTNORTHEAST at 21..33
            for (int i = 0; i < 5; ++i) ct97.push_back(null_ch);         // 34..38
            for (int i = 30; i < 65; ++i) ct97.push_back(sub84[i]);      // 39..73 -> BERLINCLOCK at 63..73
            for (int i = 0; i < 4; ++i) ct97.push_back(null_ch);         // 74..77
            for (int i = 65; i < 84; ++i) ct97.push_back(sub84[i]);      // 78..96
            assert(ct97.size() == 97);
            // Strip null_ch and verify detector recovers KA Vig P=7!
            vector<int> clean; vector<CribPt> cr;
            int idx_map[97];
            for (int i = 0; i < 97; ++i) {
                if (ct97[i] == null_ch) idx_map[i] = -1;
                else { idx_map[i] = (int)clean.size(); clean.push_back(ct97[i]); }
            }
            for (auto& cp : K4_CRIBS) {
                assert(idx_map[cp.pos] != -1);
                cr.push_back({idx_map[cp.pos], cp.pt});
            }
            int key[16];
            assert(check_poly(clean, cr, KA_INV, 7, 0, key));
            cout << "  M10 Control 20A (13 'W' Nulls Removed -> 84-char KA-Vig P=7): PASS\n";
        }

        long long subsets_tested = 0, poly_eng = 0, ak_hits = 0, hi26_hits = 0, rect_eng = 0, col_eng = 0;
        #pragma omp parallel for schedule(dynamic, 16) reduction(+:subsets_tested,poly_eng,ak_hits,hi26_hits,rect_eng,col_eng)
        for (int mask = 1; mask < (1 << 12); ++mask) {
            bool is_null[26] = {};
            for (int b = 0; b < 12; ++b) if ((mask >> b) & 1) is_null[non_crib_letters[b]] = true;
            vector<int> clean; clean.reserve(97);
            int idx_map[97];
            for (int i = 0; i < 97; ++i) {
                if (is_null[K4[i]]) idx_map[i] = -1;
                else { idx_map[i] = (int)clean.size(); clean.push_back(K4[i]); }
            }
            int N = (int)clean.size();
            if (N < 50 || N == 97) continue; // need at least 1 null removed and >=50 remaining letters
            subsets_tested++;
            vector<CribPt> cr(24);
            for (int k = 0; k < 24; ++k) cr[k] = {idx_map[K4_CRIBS[k].pos], K4_CRIBS[k].pt};

            int key[20];
            // 1. Direct Poly (P=1..16), Autokey (L=1..14), Exact 26! (P=1..10)
            for (int alpha = 0; alpha < 2; ++alpha) {
                const auto& invA = alpha ? KA_INV : AZ_INV;
                const auto& encA = alpha ? KA_ENC : AZ_ENC;
                for (int mode = 0; mode < 2; ++mode) {
                    for (int P = 1; P <= 16; ++P) {
                        if (check_poly(clean, cr, invA, P, mode, key)) {
                            bool full = true;
                            for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                            if (full) {
                                vector<int> dec(N);
                                for (int i = 0; i < N; ++i) {
                                    int c = invA[clean[i]], kk = key[i % P];
                                    dec[i] = encA[(mode == 0) ? mod26(c - kk) : mod26(kk - c)];
                                }
                                if (qg_score(dec.data(), N) > -5.5) {
                                    poly_eng++;
                                    #pragma omp critical
                                    cout << "  [20A POLY HIT] mask=" << mask << " N=" << N << " P=" << P
                                         << " PT=" << to_str(dec.data(), N) << "\n";
                                }
                            }
                        }
                    }
                    for (int P = 1; P <= 10; ++P) {
                        double ic = 0.0;
                        if (exact_26fact_periodic(clean, cr, invA, P, mode, ic) && ic > 0.062) {
                            hi26_hits++;
                            #pragma omp critical
                            cout << "  [20A 26! HIT] mask=" << mask << " N=" << N << " P=" << P << " IC=" << ic << "\n";
                        }
                    }
                }
                for (int mode = 0; mode < 3; ++mode)
                    for (int is_ctak = 0; is_ctak < 2; ++is_ctak)
                        for (int L = 1; L <= 14; ++L)
                            if (check_autokey(clean, cr, invA, L, mode, is_ctak == 1)) ak_hits++;
            }

            // 2. Rectangular K3-style Matrix Rotations (all divisors W of N where 2 <= W <= N/2)
            for (int W = 2; W * 2 <= N; ++W) {
                if (N % W != 0) continue;
                for (int op = 0; op < 8; ++op) {
                    auto perm = make_rect_perm(N, W, op);
                    auto invp = invert_vec(perm);
                    vector<int> un(N);
                    for (int i = 0; i < N; ++i) un[i] = clean[invp[i]];
                    for (int alpha = 0; alpha < 2; ++alpha) {
                        const auto& invA = alpha ? KA_INV : AZ_INV;
                        const auto& encA = alpha ? KA_ENC : AZ_ENC;
                        for (int mode = 0; mode < 2; ++mode) {
                            for (int P = 1; P <= 12; ++P) {
                                if (check_poly(un, cr, invA, P, mode, key)) {
                                    bool full = true;
                                    for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                    if (full) {
                                        vector<int> dec(N);
                                        for (int i = 0; i < N; ++i) {
                                            int c = invA[un[i]], kk = key[i % P];
                                            dec[i] = encA[(mode == 0) ? mod26(c - kk) : mod26(kk - c)];
                                        }
                                        if (qg_score(dec.data(), N) > -5.5) {
                                            rect_eng++;
                                            #pragma omp critical
                                            cout << "  [20A RECT HIT] mask=" << mask << " N=" << N << " W=" << W
                                                 << " op=" << op << " P=" << P << " PT=" << to_str(dec.data(), N) << "\n";
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // 3. Columnar W=2..6 (872 perms) on clean subsets with <= 3 null letters removed (popcount <= 3 -> 298 subsets!)
            if (__builtin_popcount(mask) <= 3) {
                for (const auto& ord : col_orders) {
                    int W = (int)ord.size();
                    vector<int> perm; perm.reserve(N);
                    for (int rk = 0; rk < W; ++rk) {
                        int c = ord[rk];
                        for (int r = 0; r * W + c < N; ++r) perm.push_back(r * W + c);
                    }
                    auto invp = invert_vec(perm);
                    vector<int> un(N);
                    for (int i = 0; i < N; ++i) un[i] = clean[invp[i]];
                    for (int alpha = 0; alpha < 2; ++alpha) {
                        const auto& invA = alpha ? KA_INV : AZ_INV;
                        const auto& encA = alpha ? KA_ENC : AZ_ENC;
                        for (int mode = 0; mode < 2; ++mode) {
                            for (int P = 1; P <= 12; ++P) {
                                if (check_poly(un, cr, invA, P, mode, key)) {
                                    bool full = true;
                                    for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                    if (full) {
                                        vector<int> dec(N);
                                        for (int i = 0; i < N; ++i) {
                                            int c = invA[un[i]], kk = key[i % P];
                                            dec[i] = encA[(mode == 0) ? mod26(c - kk) : mod26(kk - c)];
                                        }
                                        if (qg_score(dec.data(), N) > -5.5) {
                                            col_eng++;
                                            #pragma omp critical
                                            cout << "  [20A COL HIT] mask=" << mask << " N=" << N << " W=" << W
                                                 << " P=" << P << " PT=" << to_str(dec.data(), N) << "\n";
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        cout << "  20A Complete: null_subsets_tested=" << subsets_tested
             << " (out of 4,095), poly_English=" << poly_eng << ", autokey=" << ak_hits
             << ", exact26!_hiIC=" << hi26_hits << ", rect_English=" << rect_eng
             << ", col(W<=6,pop<=3)_English=" << col_eng << "\n";
    }

    // ========================================================================
    // WAVE 20B: ALL CRIB-PRESERVING PERIODIC CARDAN GRILLE / STENCIL MASKS
    //           (Period M=2..31: keep all residues hit by cribs, toggle all
    //            non-crib residues!) x Poly, Autokey, Exact 26!, & Matrix Rot!
    // ========================================================================
    cout << "\n=== WAVE 20B: CRIB-PRESERVING PERIODIC CARDAN GRILLE / STENCIL MASKS (M=2..31) ===\n";
    {
        set<array<uint8_t, 97>> mask_set;
        for (int M = 2; M <= 31; ++M) {
            vector<bool> hit(M, false);
            for (auto& cp : K4_CRIBS) hit[cp.pos % M] = true;
            vector<int> free_res;
            for (int r = 0; r < M; ++r) if (!hit[r]) free_res.push_back(r);
            if (free_res.empty()) continue;
            int nf = min((int)free_res.size(), 10);
            int lim = 1 << nf;
            for (int bm = 1; bm < lim; ++bm) {
                vector<bool> drop_r(M, false);
                for (int b = 0; b < nf; ++b) if ((bm >> b) & 1) drop_r[free_res[b]] = true;
                array<uint8_t, 97> keep{}; keep.fill(1);
                int cnt = 0;
                for (int i = 0; i < 97; ++i) {
                    if (drop_r[i % M]) keep[i] = 0; else cnt++;
                }
                if (cnt >= 55 && cnt < 97) mask_set.insert(keep);
            }
        }
        vector<array<uint8_t, 97>> grilles(mask_set.begin(), mask_set.end());
        long long g_poly = 0, g_ak = 0, g_26 = 0, g_rect = 0;
        #pragma omp parallel for schedule(dynamic, 32) reduction(+:g_poly,g_ak,g_26,g_rect)
        for (size_t gi = 0; gi < grilles.size(); ++gi) {
            const auto& keep = grilles[gi];
            vector<int> clean; clean.reserve(97);
            int idx_map[97];
            for (int i = 0; i < 97; ++i) {
                if (!keep[i]) idx_map[i] = -1;
                else { idx_map[i] = (int)clean.size(); clean.push_back(K4[i]); }
            }
            int N = (int)clean.size();
            vector<CribPt> cr(24);
            for (int k = 0; k < 24; ++k) cr[k] = {idx_map[K4_CRIBS[k].pos], K4_CRIBS[k].pt};
            int key[20];
            for (int alpha = 0; alpha < 2; ++alpha) {
                const auto& invA = alpha ? KA_INV : AZ_INV;
                const auto& encA = alpha ? KA_ENC : AZ_ENC;
                for (int mode = 0; mode < 2; ++mode) {
                    for (int P = 1; P <= 16; ++P) {
                        if (check_poly(clean, cr, invA, P, mode, key)) {
                            bool full = true;
                            for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                            if (full) {
                                vector<int> dec(N);
                                for (int i = 0; i < N; ++i) {
                                    int c = invA[clean[i]], kk = key[i % P];
                                    dec[i] = encA[(mode == 0) ? mod26(c - kk) : mod26(kk - c)];
                                }
                                if (qg_score(dec.data(), N) > -5.5) g_poly++;
                            }
                        }
                    }
                    for (int P = 1; P <= 10; ++P) {
                        double ic = 0.0;
                        if (exact_26fact_periodic(clean, cr, invA, P, mode, ic) && ic > 0.062) g_26++;
                    }
                }
                for (int mode = 0; mode < 3; ++mode)
                    for (int is_ctak = 0; is_ctak < 2; ++is_ctak)
                        for (int L = 1; L <= 14; ++L)
                            if (check_autokey(clean, cr, invA, L, mode, is_ctak == 1)) g_ak++;
            }
            for (int W = 2; W * 2 <= N; ++W) {
                if (N % W != 0) continue;
                for (int op = 0; op < 8; ++op) {
                    auto perm = make_rect_perm(N, W, op);
                    auto invp = invert_vec(perm);
                    vector<int> un(N);
                    for (int i = 0; i < N; ++i) un[i] = clean[invp[i]];
                    for (int alpha = 0; alpha < 2; ++alpha) {
                        const auto& invA = alpha ? KA_INV : AZ_INV;
                        const auto& encA = alpha ? KA_ENC : AZ_ENC;
                        for (int mode = 0; mode < 2; ++mode) {
                            for (int P = 1; P <= 12; ++P) {
                                if (check_poly(un, cr, invA, P, mode, key)) {
                                    bool full = true;
                                    for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                    if (full) {
                                        vector<int> dec(N);
                                        for (int i = 0; i < N; ++i) {
                                            int c = invA[un[i]], kk = key[i % P];
                                            dec[i] = encA[(mode == 0) ? mod26(c - kk) : mod26(kk - c)];
                                        }
                                        if (qg_score(dec.data(), N) > -5.5) g_rect++;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        cout << "  20B Complete: unique_periodic_grilles=" << grilles.size()
             << " (M=2..31), poly_English=" << g_poly << ", autokey=" << g_ak
             << ", exact26!_hiIC=" << g_26 << ", rect_English=" << g_rect << "\n";
    }

    // ========================================================================
    // WAVE 20C: ARBITRARY INTER-CRIB NULLS (n1 in 0..21, n2 in 0..29 -> 660
    //           placements!) x BASE-10 GROMARK (10^5 PRIMERS x AZ/KA & EXACT 26!)
    //           + PROGRESSIVE KEYS (P=1..14, step=1..25)!
    // ========================================================================
    cout << "\n=== WAVE 20C: ARBITRARY INTER-CRIB NULLS (660 PLACEMENTS) x GROMARK (26!) & PROGRESSIVE ===\n";
    {
        // M10 Positive Control 20C: Exact 26! Base-10 Gromark with 5 nulls before crib1 & 7 nulls between crib1 & crib2!
        {
            array<int, 26> S_c;
            for (int i = 0; i < 26; ++i) S_c[i] = (i * 19 + 3) % 26;
            int g[97];
            g[0]=2; g[1]=7; g[2]=1; g[3]=8; g[4]=2;
            for (int i = 5; i < 97; ++i) g[i] = (g[i - 5] + g[i - 4]) % 10;
            // Effective crib1 starts at 21 - 5 = 16; effective crib2 starts at 63 - 5 - 7 = 51
            int syn[24];
            for (int k = 0; k < 24; ++k) {
                int eff = (k < 13) ? (16 + k) : (51 + (k - 13));
                syn[k] = mod26(S_c[K4_CRIBS[k].pt] + g[eff]);
            }
            // Verify detector recovers (s1=16, s2=51)!
            bool found = false;
            for (int s1 = 0; s1 <= 21; ++s1) {
                int p2u[26], u2p[26]; fill(begin(p2u), end(p2u), -1); fill(begin(u2p), end(u2p), -1);
                bool ok1 = true;
                for (int k = 0; k < 13; ++k) {
                    int u = mod26(syn[k] - g[s1 + k]), p = K4_CRIBS[k].pt;
                    if ((p2u[p] != -1 && p2u[p] != u) || (u2p[u] != -1 && u2p[u] != p)) { ok1 = false; break; }
                    p2u[p] = u; u2p[u] = p;
                }
                if (!ok1) continue;
                for (int s2 = s1 + 13; s2 <= 63; ++s2) {
                    int p2[26], u2[26]; copy(p2u, p2u + 26, p2); copy(u2p, u2p + 26, u2);
                    bool ok2 = true;
                    for (int k = 13; k < 24; ++k) {
                        int u = mod26(syn[k] - g[s2 + (k - 13)]), p = K4_CRIBS[k].pt;
                        if ((p2[p] != -1 && p2[p] != u) || (u2[u] != -1 && u2[u] != p)) { ok2 = false; break; }
                        p2[p] = u; u2[u] = p;
                    }
                    if (ok2 && s1 == 16 && s2 == 51) found = true;
                }
            }
            assert(found);
            cout << "  M10 Control 20C (Exact 26! Base-10 Gromark + 5 pre-nulls + 7 inter-crib nulls): PASS\n";
        }

        // 20C-1: Base-10 Gromark (10^5 primers x ALL 22x30=660 null placements x AZ/KA x Vig/Beau x EXACT 26!)
        int k4c_az[24], k4c_ka[24];
        for (int k = 0; k < 24; ++k) {
            k4c_az[k] = AZ_INV[K4[K4_CRIBS[k].pos]];
            k4c_ka[k] = KA_INV[K4[K4_CRIBS[k].pos]];
        }
        long long grom_tested = 0, grom_26hits = 0, grom_azka = 0;
        #pragma omp parallel for schedule(dynamic, 1024) reduction(+:grom_tested,grom_26hits,grom_azka)
        for (int primer = 0; primer < 100000; ++primer) {
            int g[80];
            int tmp = primer;
            for (int i = 4; i >= 0; --i) { g[i] = tmp % 10; tmp /= 10; }
            for (int i = 5; i < 80; ++i) { int v = g[i - 5] + g[i - 4]; g[i] = v >= 10 ? v - 10 : v; }

            for (int alpha = 0; alpha < 2; ++alpha) {
                const int* cv = alpha ? k4c_ka : k4c_az;
                for (int mode = 0; mode < 2; ++mode) {
                    for (int s1 = 0; s1 <= 21; ++s1) {
                        int p2u[26], u2p[26];
                        fill(begin(p2u), end(p2u), -1); fill(begin(u2p), end(u2p), -1);
                        bool ok1 = true;
                        for (int k = 0; k < 13; ++k) {
                            int u = (mode == 0) ? mod26(cv[k] - g[s1 + k]) : mod26(g[s1 + k] - cv[k]);
                            int p = K4_CRIBS[k].pt;
                            if ((p2u[p] != -1 && p2u[p] != u) || (u2p[u] != -1 && u2p[u] != p)) { ok1 = false; break; }
                            p2u[p] = u; u2p[u] = p;
                        }
                        if (!ok1) { grom_tested += 30; continue; }
                        for (int n2 = 0; n2 < 30; ++n2) {
                            grom_tested++;
                            int s2 = s1 + 42 - n2;
                            if (s2 < s1 + 13) continue;
                            int p2[26], u2[26]; copy(p2u, p2u + 26, p2); copy(u2p, u2p + 26, u2);
                            bool ok2 = true;
                            for (int k = 13; k < 24; ++k) {
                                int u = (mode == 0) ? mod26(cv[k] - g[s2 + (k - 13)]) : mod26(g[s2 + (k - 13)] - cv[k]);
                                int p = K4_CRIBS[k].pt;
                                if ((p2[p] != -1 && p2[p] != u) || (u2[u] != -1 && u2[u] != p)) { ok2 = false; break; }
                                p2[p] = u; u2[u] = p;
                            }
                            if (ok2) {
                                grom_26hits++;
                                // Check if S is identity on AZ/KA (standard Gromark)
                                const auto& invA = alpha ? KA_INV : AZ_INV;
                                bool id_ok = true;
                                for (int p = 0; p < 26; ++p) if (p2[p] != -1 && p2[p] != invA[p]) id_ok = false;
                                if (id_ok) grom_azka++;
                                #pragma omp critical
                                cout << "  [20C-1 GROM NULL 26! SURVIVOR] primer=" << primer << " a=" << alpha
                                     << " m=" << mode << " s1=" << s1 << " s2=" << s2 << " std=" << id_ok << "\n";
                            }
                        }
                    }
                }
            }
        }
        cout << "  20C-1 Base-10 Gromark x 660 Arbitrary Null Placements x EXACT 26!: tested="
             << grom_tested << " x 26!, survivors_26!=" << grom_26hits << ", std_AZ/KA=" << grom_azka << "\n";

        // 20C-2: Progressive Keys (AZ/KA, P=1..14, step=1..25) x ALL 660 Arbitrary Null Placements (n1=0..21, n2=0..29)
        long long prog_tested = 0, prog_hits = 0;
        #pragma omp parallel for schedule(dynamic) reduction(+:prog_tested,prog_hits)
        for (int n1 = 0; n1 <= 21; ++n1) {
            for (int n2 = 0; n2 < 30; ++n2) {
                int eff_pos[24];
                for (int k = 0; k < 13; ++k) eff_pos[k] = (21 - n1) + k;
                for (int k = 13; k < 24; ++k) eff_pos[k] = (63 - n1 - n2) + (k - 13);
                for (int alpha = 0; alpha < 2; ++alpha) {
                    const auto& invA = alpha ? KA_INV : AZ_INV;
                    for (int mode = 0; mode < 2; ++mode) {
                        for (int P = 1; P <= 14; ++P) {
                            for (int step = 1; step < 26; ++step) {
                                prog_tested++;
                                int key[16]; fill(begin(key), end(key), -1);
                                bool ok = true;
                                for (int k = 0; k < 24; ++k) {
                                    int c = invA[K4[K4_CRIBS[k].pos]], p = invA[K4_CRIBS[k].pt];
                                    int blk = eff_pos[k] / P;
                                    int kk = (mode == 0) ? mod26(c - p - blk * step) : mod26(c + p - blk * step);
                                    int r = eff_pos[k] % P;
                                    if (key[r] != -1 && key[r] != kk) { ok = false; break; }
                                    key[r] = kk;
                                }
                                if (ok) {
                                    prog_hits++;
                                    #pragma omp critical
                                    cout << "  [20C-2 PROG NULL HIT] n1=" << n1 << " n2=" << n2
                                         << " a=" << alpha << " m=" << mode << " P=" << P << " step=" << step << "\n";
                                }
                            }
                        }
                    }
                }
            }
        }
        cout << "  20C-2 Progressive Keys (P=1..14, step=1..25) x 660 Arbitrary Null Placements: tested="
             << prog_tested << ", hits=" << prog_hits << "\n";
    }

    cout << "\n=== WAVE 20 COMPLETE ===\n";
    return 0;
}
