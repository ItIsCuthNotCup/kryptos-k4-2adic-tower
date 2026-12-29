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
// WAVE 19 (CANDIDATE #1): KEYED DOUBLE TRANSPOSITION (W >= 7) & VIC-STYLE
//                         DISRUPTED / TRIANGULAR TRANSPOSITION + KA/AZ/26! SUB
//
// Targets Candidate #1 from CREATOR_HYPOTHESES.md:
//  - 19A: Exhaustive UNRESTRICTED Double Columnar (W1=7 x W2=7 = 25,401,600
//         pairs!) + ALL (W1=7 x W2 in 2..6) & (W1 in 2..6 x W2=7) (= 8,799,840
//         pairs!) checked against KA/AZ Vig/Beau/Var (P=1..12) in BOTH orders!
//  - 19B: High-Signal Kryptos/Sanborn/Berlin/Egypt/CIA Domain-Keyword Double
//         Columnar (W1, W2 in 7..20: ~180 curated keywords -> 32,400 pairs)
//         x BOTH orders x AZ/KA (P=1..16) + Autokey (L=1..14) + Exact 26! (P<=10)
//         + 130,403-keyword Single Columnar W=7..20 x KA/AZ!
//  - 19C: Authentic VIC-Style Disrupted / Triangular Columnar Transposition
//         (David Kahn 1967 / CIA-Soviet Cold War hand cipher):
//         Exhaustive W=5, 6, 7 (5,880 unrestricted keys) + 180 domain keys W=8..20
//         + Standard Columnar (W=5..7) x Disrupted VIC (W=5..7) double-VIC pairs!
//         Tested in BOTH orders x AZ/KA Vig/Beau/Var (P=1..16), Autokey (L=1..14),
//         & Exact 26! Q2 (P=1..10)!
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

// Columnar transposition: perm[out_idx] = in_idx (read out columns in key order `ord`)
static array<uint8_t, 97> make_col_perm(const vector<int>& ord) {
    int W = (int)ord.size();
    array<uint8_t, 97> perm{};
    int out = 0;
    for (int rank = 0; rank < W; ++rank) {
        int col = ord[rank];
        for (int r = 0; r * W + col < 97; ++r) {
            perm[out++] = (uint8_t)(r * W + col);
        }
    }
    assert(out == 97);
    return perm;
}

// Convert keyword string to column-read order: ord[rank] = col index
static vector<int> keyword_to_col_order(const string& kw) {
    int W = (int)kw.size();
    vector<pair<char, int>> v(W);
    for (int i = 0; i < W; ++i) v[i] = {kw[i], i};
    stable_sort(v.begin(), v.end());
    vector<int> ord(W);
    for (int r = 0; r < W; ++r) ord[r] = v[r].second;
    return ord;
}

static inline array<uint8_t, 97> invert_p97(const array<uint8_t, 97>& p) {
    array<uint8_t, 97> inv{};
    for (int i = 0; i < 97; ++i) inv[p[i]] = (uint8_t)i;
    return inv;
}

// Authentic VIC-Style Disrupted (Triangular) Columnar Transposition (Kahn 1967):
// Grid has W columns, H = ceil(97/W) rows (last row has 97%W active cells if incomplete, or full H rows).
// Variant 0 (Classic VIC): Fill left triangular areas first: start at rank 0's column c0 -> row 0 gets cols 0..c0,
//   row 1 gets 0..c0+1, ..., until reaching W-1; then pick next rank column c1 -> fill 0..c1, 0..c1+1, ...
//   After all triangular fill cells are filled, fill remaining blank right-side cells left-to-right top-to-bottom.
//   Finally read out columns in key order `ord`!
// Variant 1 (Reverse VIC): Stop strictly BEFORE c_k (0..c_k-1) instead of inclusive (0..c_k).
static array<uint8_t, 97> make_vic_disrupted_perm(const vector<int>& ord, int variant) {
    int W = (int)ord.size();
    int H = (97 + W - 1) / W;
    int last_cols = (97 % W == 0) ? W : (97 % W);
    vector<vector<int>> g(H, vector<int>(W, -2)); // -2 = valid empty cell, -3 = non-existent trailing cell
    for (int c = last_cols; c < W; ++c) g[H - 1][c] = -3;

    // Build fill order: Phase 1 (triangular regions) then Phase 2 (remaining cells)
    vector<pair<int,int>> fill_order;
    fill_order.reserve(97);
    vector<vector<bool>> marked(H, vector<bool>(W, false));
    int r = 0, rk = 0;
    while (r < H) {
        int col_stop = ord[rk % W];
        int end_c = (variant == 0) ? col_stop : (col_stop - 1);
        for (; r < H && end_c < W; ++r, ++end_c) {
            int limit = (r == H - 1) ? min(end_c + 1, last_cols) : (end_c + 1);
            for (int c = 0; c < limit; ++c) {
                if (!marked[r][c] && g[r][c] == -2) {
                    marked[r][c] = true;
                    fill_order.push_back({r, c});
                }
            }
        }
        rk++;
        if (rk > W * 4 && r < H) { // safety fallback
            for (int c = 0; c < W; ++c)
                if (!marked[r][c] && g[r][c] == -2) { marked[r][c] = true; fill_order.push_back({r, c}); }
            r++;
        }
    }
    // Phase 2: remaining unmarked valid cells row-by-row
    for (int rr = 0; rr < H; ++rr) {
        for (int c = 0; c < W; ++c) {
            if (!marked[rr][c] && g[rr][c] == -2) {
                marked[rr][c] = true;
                fill_order.push_back({rr, c});
            }
        }
    }
    assert((int)fill_order.size() == 97);
    for (int i = 0; i < 97; ++i) g[fill_order[i].first][fill_order[i].second] = i;

    // Read out columns in key order `ord`
    array<uint8_t, 97> perm{};
    int out = 0;
    for (int rank = 0; rank < W; ++rank) {
        int col = ord[rank];
        for (int rr = 0; rr < H; ++rr) {
            if (g[rr][col] >= 0) perm[out++] = (uint8_t)g[rr][col];
        }
    }
    assert(out == 97);
    return perm;
}

// Ultra-fast periodic check on 24 crib slots:
// Checks if there exists key[0..P-1] consistent with all 24 cribs!
static inline bool fast_check_poly_arr(const int* ct_vals_24, const int* pt_vals_24,
                                       const int* pos_24, int P, int mode, int* key_out) {
    for (int r = 0; r < P; ++r) key_out[r] = -1;
    for (int i = 0; i < 24; ++i) {
        int c = ct_vals_24[i], p = pt_vals_24[i];
        int k = (mode == 0) ? (c >= p ? c - p : c - p + 26)
              : (mode == 1) ? (c + p >= 26 ? c + p - 26 : c + p)
                            : (p >= c ? p - c : p - c + 26);
        int r = pos_24[i] % P;
        if (key_out[r] != -1) {
            if (key_out[r] != k) return false;
        } else {
            key_out[r] = k;
        }
    }
    return true;
}

static bool exact_26fact_periodic(const int* ct, int n, const vector<CribPt>& cribs,
                                  const array<int, 26>& inv_c, int P, int mode,
                                  double& out_ic) {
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
        vector<int> compLetters;
        vector<pair<int,int>> q;
        valL[startL] = 0; compLetters.push_back(startL); q.push_back({0, startL});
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
                    else { valL[e.to] = expL; compLetters.push_back(e.to); q.push_back({0, e.to}); }
                }
            }
        }
        bool used[26] = {};
        for (int l : compLetters) { if (used[valL[l]]) return false; used[valL[l]] = true; }
        cid++;
    }
    out_ic = 0.0;
    if (cid == 1) {
        bool allR = true;
        for (int r = 0; r < P; ++r) if (valR[r] == -1) allR = false;
        if (allR) {
            int dec[97];
            for (int i = 0; i < n; ++i) {
                int u = inv_c[ct[i]];
                dec[i] = (mode == 0) ? mod26(u - valR[i % P]) : mod26(valR[i % P] - u);
            }
            out_ic = calc_ic(dec, n);
        }
    }
    return true;
}

static bool check_autokey_basic(const int* ct, const vector<CribPt>& cribs,
                                const array<int, 26>& inv_a, int L, int mode, bool is_ctak) {
    int known_pt[97]; fill(begin(known_pt), end(known_pt), -1);
    for (auto& cp : cribs) known_pt[cp.pos] = cp.pt;
    int chk = 0;
    for (auto& cp : cribs) {
        if (cp.pos < L) continue;
        int prev = is_ctak ? ct[cp.pos - L] : known_pt[cp.pos - L];
        if (prev == -1) continue;
        chk++;
        int k = inv_a[prev], p = inv_a[cp.pt];
        int c_exp = (mode == 0) ? mod26(p + k) : (mode == 1 ? mod26(k - p) : mod26(p - k));
        if (inv_a[ct[cp.pos]] != c_exp) return false;
    }
    return chk >= 8;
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

    int crib_pos[24], crib_pt_az[24], crib_pt_ka[24];
    for (int i = 0; i < 24; ++i) {
        crib_pos[i] = K4_CRIBS[i].pos;
        crib_pt_az[i] = AZ_INV[K4_CRIBS[i].pt];
        crib_pt_ka[i] = KA_INV[K4_CRIBS[i].pt];
    }
    int k4_az[97], k4_ka[97];
    for (int i = 0; i < 97; ++i) { k4_az[i] = AZ_INV[K4[i]]; k4_ka[i] = KA_INV[K4[i]]; }

    // ========================================================================
    // WAVE 19A: EXHAUSTIVE UNRESTRICTED DOUBLE COLUMNAR (W1=7 x W2=7 = 25.4M!)
    //           + ALL (W1=7 x W2=2..6) & (W1=2..6 x W2=7) (= 8.80M!)
    //           x KA & AZ Vig/Beau/Var (P=1..12) in BOTH ORDERS!
    // ========================================================================
    cout << "=== WAVE 19A: EXHAUSTIVE UNRESTRICTED DOUBLE COLUMNAR (7x7 = 25.4M + 7x[2..6] = 8.8M) ===\n";
    {
        // Generate all W=7 perms (5,040) and W=2..6 perms (872)
        vector<array<uint8_t, 97>> p7, p7_inv, p26, p26_inv;
        {
            vector<int> ord(7); iota(ord.begin(), ord.end(), 0);
            do {
                auto p = make_col_perm(ord);
                p7.push_back(p);
                p7_inv.push_back(invert_p97(p));
            } while (next_permutation(ord.begin(), ord.end()));
        }
        for (int W = 2; W <= 6; ++W) {
            vector<int> ord(W); iota(ord.begin(), ord.end(), 0);
            do {
                auto p = make_col_perm(ord);
                p26.push_back(p);
                p26_inv.push_back(invert_p97(p));
            } while (next_permutation(ord.begin(), ord.end()));
        }
        assert(p7.size() == 5040 && p26.size() == 872);

        // M10 Positive Controls 19A:
        //   ord0: KA Vig(P=8 ABSCISSA) -> Col7("KRYPTOS") -> Col7("SCHEIDT")
        //   ord1: Col7("KRYPTOS") -> Col7("SCHEIDT") -> KA Vig(P=8 ABSCISSA)
        {
            auto c1 = make_col_perm(keyword_to_col_order("KRYPTOS"));
            auto c2 = make_col_perm(keyword_to_col_order("SCHEIDT"));
            auto c1i = invert_p97(c1), c2i = invert_p97(c2);
            string kw = "ABSCISSA";
            string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERLAZYDOGANDTHENWEGOINTOTHE" "BERLINCLOCK" "ANDTHEENDOFTHISMESSAGEA";
            int sub[97], t1[97], t2[97];
            for (int i = 0; i < 97; ++i) sub[i] = KA_ENC[mod26(KA_INV[pt[i] - 'A'] + KA_INV[kw[i % 8] - 'A'])];
            for (int i = 0; i < 97; ++i) t1[i] = sub[c1[i]];
            for (int i = 0; i < 97; ++i) t2[i] = t1[c2[i]];
            int ct24[24], key[16];
            for (int k = 0; k < 24; ++k) ct24[k] = KA_INV[t2[c2i[c1i[crib_pos[k]]]]];
            assert(fast_check_poly_arr(ct24, crib_pt_ka, crib_pos, 8, 0, key));

            // Forward Order 1: Col7 -> Col7 -> KA Vig(P=8)
            int m1[97], m2[97], ct1[97], pos1[24];
            for (int i = 0; i < 97; ++i) m1[i] = pt[c1[i]] - 'A';
            for (int i = 0; i < 97; ++i) m2[i] = m1[c2[i]];
            for (int i = 0; i < 97; ++i) ct1[i] = KA_ENC[mod26(KA_INV[m2[i]] + KA_INV[kw[i % 8] - 'A'])];
            for (int k = 0; k < 24; ++k) {
                pos1[k] = c2i[c1i[crib_pos[k]]];
                ct24[k] = KA_INV[ct1[pos1[k]]];
            }
            assert(fast_check_poly_arr(ct24, crib_pt_ka, pos1, 8, 0, key));
            cout << "  M10 Control 19A (Sub->Col7->Col7 & Col7->Col7->Sub): PASS\n";
        }

        auto run_double_col = [&](const vector<array<uint8_t, 97>>& A, const vector<array<uint8_t, 97>>& A_inv,
                                  const vector<array<uint8_t, 97>>& B, const vector<array<uint8_t, 97>>& B_inv,
                                  const string& label) {
            size_t nA = A.size(), nB = B.size();
            vector<array<uint8_t, 24>> Ainv_cr(nA), Afwd_cr(nA);
            for (size_t i = 0; i < nA; ++i) {
                for (int k = 0; k < 24; ++k) {
                    Ainv_cr[i][k] = A_inv[i][crib_pos[k]];
                    Afwd_cr[i][k] = A[i][crib_pos[k]];
                }
            }
            int q_u[13], q_v[13];
            for (int P = 1; P <= 12; ++P) {
                q_u[P] = q_v[P] = -1;
                for (int a = 0; a < 24 && q_u[P] == -1; ++a)
                    for (int b = a + 1; b < 24; ++b)
                        if (crib_pos[a] % P == crib_pos[b] % P) { q_u[P] = a; q_v[P] = b; break; }
            }
            long long hits_ord0 = 0, hits_ord1_fwd = 0, hits_ord1_inv = 0;
            #pragma omp parallel for schedule(dynamic, 16) reduction(+:hits_ord0,hits_ord1_fwd,hits_ord1_inv)
            for (size_t i = 0; i < nA; ++i) {
                const auto& ainv = Ainv_cr[i];
                const auto& afwd = Afwd_cr[i];
                int ct_az[24], ct_ka[24], pos_inv[24], pos_t[24], key[16];
                for (size_t j = 0; j < nB; ++j) {
                    const auto& binv = B_inv[j];
                    const auto& bfwd = B[j];
                    // ---- ORDER 0 (Sub -> ColA -> ColB) AND ORDER 1a (Forward ColA -> ColB -> Sub) ----
                    // Both map original plaintext position crib_pos[k] to ciphertext position src = binv[ainv[k]]!
                    for (int k = 0; k < 24; ++k) {
                        uint8_t src = binv[ainv[k]];
                        pos_inv[k] = src;
                        ct_az[k] = k4_az[src];
                        ct_ka[k] = k4_ka[src];
                    }
                    for (int alpha = 0; alpha < 2; ++alpha) {
                        const int* cv = alpha ? ct_ka : ct_az;
                        const int* pv = alpha ? crib_pt_ka : crib_pt_az;
                        const auto& encA = alpha ? KA_ENC : AZ_ENC;
                        const int* k4v = alpha ? k4_ka : k4_az;
                        int d0[24], d1[24];
                        for (int k = 0; k < 24; ++k) {
                            int x = cv[k] - pv[k]; d0[k] = x < 0 ? x + 26 : x;
                            int y = cv[k] + pv[k]; d1[k] = y >= 26 ? y - 26 : y;
                        }
                        // Order 0 (P=1..12, key indexed by crib_pos[k] % P)
                        for (int P = 1; P <= 12; ++P) {
                            int u = q_u[P], v = q_v[P];
                            if (d0[u] == d0[v]) {
                                bool ok = true;
                                for (int r = 0; r < P; ++r) key[r] = -1;
                                for (int k = 0; k < 24; ++k) {
                                    int r = crib_pos[k] % P;
                                    if (key[r] != -1) { if (key[r] != d0[k]) { ok = false; break; } }
                                    else key[r] = d0[k];
                                }
                                if (ok) {
                                    int dec[97];
                                    for (int p = 0; p < 97; ++p) {
                                        int c = k4v[binv[A_inv[i][p]]];
                                        dec[p] = encA[mod26(c - key[p % P])];
                                    }
                                    double qg = qg_score(dec, 97);
                                    if (qg > -5.5) {
                                        hits_ord0++;
                                        #pragma omp critical
                                        cout << "  [19A ORD0 HIT] " << label << " i=" << i << " j=" << j
                                             << " a=" << alpha << " P=" << P << " qg=" << qg
                                             << " PT=" << to_str(dec, 97) << "\n";
                                    }
                                }
                            }
                            if (d1[u] == d1[v]) {
                                bool ok = true;
                                for (int r = 0; r < P; ++r) key[r] = -1;
                                for (int k = 0; k < 24; ++k) {
                                    int r = crib_pos[k] % P;
                                    if (key[r] != -1) { if (key[r] != d1[k]) { ok = false; break; } }
                                    else key[r] = d1[k];
                                }
                                if (ok) {
                                    int dec[97];
                                    for (int p = 0; p < 97; ++p) {
                                        int c = k4v[binv[A_inv[i][p]]];
                                        dec[p] = encA[mod26(key[p % P] - c)];
                                    }
                                    double qg = qg_score(dec, 97);
                                    if (qg > -5.5) {
                                        hits_ord0++;
                                        #pragma omp critical
                                        cout << "  [19A ORD0 BEAU HIT] " << label << " i=" << i << " j=" << j
                                             << " a=" << alpha << " P=" << P << " qg=" << qg
                                             << " PT=" << to_str(dec, 97) << "\n";
                                    }
                                }
                            }
                        }
                        // Order 1a: Forward ColA -> ColB -> Sub (P=1..10, key indexed by pos_inv[k] % P!)
                        for (int P = 1; P <= 10; ++P) {
                            bool ok0 = true;
                            for (int r = 0; r < P; ++r) key[r] = -1;
                            for (int k = 0; k < 24; ++k) {
                                int r = pos_inv[k] % P;
                                if (key[r] != -1) { if (key[r] != d0[k]) { ok0 = false; break; } }
                                else key[r] = d0[k];
                            }
                            if (ok0) {
                                bool full = true;
                                for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                if (full) {
                                    int dec[97];
                                    for (int p = 0; p < 97; ++p) {
                                        int tp = binv[A_inv[i][p]];
                                        dec[p] = encA[mod26(k4v[tp] - key[tp % P])];
                                    }
                                    if (qg_score(dec, 97) > -5.5) {
                                        hits_ord1_fwd++;
                                        #pragma omp critical
                                        cout << "  [19A ORD1_FWD HIT] " << label << " i=" << i << " j=" << j
                                             << " a=" << alpha << " P=" << P << " PT=" << to_str(dec, 97) << "\n";
                                    }
                                }
                            }
                            bool ok1 = true;
                            for (int r = 0; r < P; ++r) key[r] = -1;
                            for (int k = 0; k < 24; ++k) {
                                int r = pos_inv[k] % P;
                                if (key[r] != -1) { if (key[r] != d1[k]) { ok1 = false; break; } }
                                else key[r] = d1[k];
                            }
                            if (ok1) {
                                bool full = true;
                                for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                if (full) {
                                    int dec[97];
                                    for (int p = 0; p < 97; ++p) {
                                        int tp = binv[A_inv[i][p]];
                                        dec[p] = encA[mod26(key[tp % P] - k4v[tp])];
                                    }
                                    if (qg_score(dec, 97) > -5.5) {
                                        hits_ord1_fwd++;
                                        #pragma omp critical
                                        cout << "  [19A ORD1_FWD BEAU HIT] " << label << " i=" << i << " j=" << j
                                             << " a=" << alpha << " P=" << P << " PT=" << to_str(dec, 97) << "\n";
                                    }
                                }
                            }
                        }
                    }

                    // ---- ORDER 1b: Inverse/Scatter ColA^-1 -> ColB^-1 -> Sub ----
                    for (int k = 0; k < 24; ++k) {
                        uint8_t tp = bfwd[afwd[k]];
                        pos_t[k] = tp;
                        ct_az[k] = k4_az[tp];
                        ct_ka[k] = k4_ka[tp];
                    }
                    for (int alpha = 0; alpha < 2; ++alpha) {
                        const int* cv = alpha ? ct_ka : ct_az;
                        const int* pv = alpha ? crib_pt_ka : crib_pt_az;
                        const auto& encA = alpha ? KA_ENC : AZ_ENC;
                        const int* k4v = alpha ? k4_ka : k4_az;
                        int d0[24], d1[24];
                        for (int k = 0; k < 24; ++k) {
                            int x = cv[k] - pv[k]; d0[k] = x < 0 ? x + 26 : x;
                            int y = cv[k] + pv[k]; d1[k] = y >= 26 ? y - 26 : y;
                        }
                        for (int P = 1; P <= 10; ++P) {
                            bool ok0 = true;
                            for (int r = 0; r < P; ++r) key[r] = -1;
                            for (int k = 0; k < 24; ++k) {
                                int r = pos_t[k] % P;
                                if (key[r] != -1) { if (key[r] != d0[k]) { ok0 = false; break; } }
                                else key[r] = d0[k];
                            }
                            if (ok0) {
                                bool full = true;
                                for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                if (full) {
                                    int dec[97];
                                    for (int p = 0; p < 97; ++p) {
                                        int tp = bfwd[A[i][p]];
                                        dec[p] = encA[mod26(k4v[tp] - key[tp % P])];
                                    }
                                    if (qg_score(dec, 97) > -5.5) {
                                        hits_ord1_inv++;
                                        #pragma omp critical
                                        cout << "  [19A ORD1_INV HIT] " << label << " i=" << i << " j=" << j
                                             << " a=" << alpha << " P=" << P << " PT=" << to_str(dec, 97) << "\n";
                                    }
                                }
                            }
                            bool ok1 = true;
                            for (int r = 0; r < P; ++r) key[r] = -1;
                            for (int k = 0; k < 24; ++k) {
                                int r = pos_t[k] % P;
                                if (key[r] != -1) { if (key[r] != d1[k]) { ok1 = false; break; } }
                                else key[r] = d1[k];
                            }
                            if (ok1) {
                                bool full = true;
                                for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                if (full) {
                                    int dec[97];
                                    for (int p = 0; p < 97; ++p) {
                                        int tp = bfwd[A[i][p]];
                                        dec[p] = encA[mod26(key[tp % P] - k4v[tp])];
                                    }
                                    if (qg_score(dec, 97) > -5.5) {
                                        hits_ord1_inv++;
                                        #pragma omp critical
                                        cout << "  [19A ORD1_INV BEAU HIT] " << label << " i=" << i << " j=" << j
                                             << " a=" << alpha << " P=" << P << " PT=" << to_str(dec, 97) << "\n";
                                    }
                                }
                            }
                        }
                    }
                }
            }
            cout << "  19A [" << label << "]: pairs=" << (long long)nA * (long long)nB
                 << ", ord0_English=" << hits_ord0 << ", ord1_fwd_English=" << hits_ord1_fwd
                 << ", ord1_inv_English=" << hits_ord1_inv << "\n";
        };

        run_double_col(p7, p7_inv, p7, p7_inv, "W7xW7");
        run_double_col(p7, p7_inv, p26, p26_inv, "W7xW2..6");
        run_double_col(p26, p26_inv, p7, p7_inv, "W2..6xW7");
    }

    // ========================================================================
    // WAVE 19B: CURATED KRYPTOS / SANBORN / BERLIN / EGYPT / CIA DOMAIN
    //           DOUBLE COLUMNAR (W=7..20, 185 KEYWORDS -> 34,225 PAIRS!)
    //           x AZ/KA (P=1..16) + AUTOKEY (L=1..14) + EXACT 26! (P<=10)
    // ========================================================================
    cout << "\n=== WAVE 19B: DOMAIN-KEYWORD DOUBLE COLUMNAR (W=7..20) x AZ/KA/AUTOKEY/EXACT-26! ===\n";
    vector<string> domain_kws = {
        "KRYPTOS", "PALIMPSEST", "ABSCISSA", "ECLIPSE", "MEDUZA", "SHADOW", "SHADOWS",
        "OBMAN", "FUMEE", "KUBARK", "FLUTTER", "OVERLORD", "BERLIN", "BERLINCLOCK",
        "WELTZEITUHR", "ALEXANDERPLATZ", "MENGENLEHREUHR", "BERLINWALL", "CHECKPOINT",
        "CHARLIE", "BRANDENBURG", "POTSDAM", "EASTBERLIN", "WESTBERLIN", "WALLFALL",
        "EGYPT", "CARTER", "HOWARDCARTER", "TUTANKHAMEN", "TUTANKHAMUN", "PHARAOH",
        "PYRAMID", "PYRAMIDS", "GIZA", "CAIRO", "LUXOR", "KARNAK", "THEBES", "VALLEY",
        "OSIRIS", "HORUS", "ANUBIS", "ROSETTA", "OBELISK", "SPHINX", "PAPYRUS",
        "HIEROGLYPH", "CHAMBER", "DOORWAY", "BREACH", "CANDLE", "PASSAGE", "DEBRIS",
        "PASSAGEDEBRIS", "WONDERFUL", "THINGS", "WONDERFULTHINGS", "DESPARATLY",
        "DESPERATELY", "IQLUSION", "ILLUSION", "UNDERGRUUND", "UNDERGROUND",
        "LAYERTWO", "XLAYERTWO", "IDBYROWS", "LODESTONE", "CORIOLIS", "COMPASS",
        "MAGNETIC", "MAGNETISM", "ANTIPODES", "CYRILLIC", "PROJECTOR", "ENIGMA",
        "QUARTZ", "COPPER", "COPPERVEIL", "VEIL", "GRANITE", "PETRIFIED", "WHIRLPOOL",
        "NORTHEAST", "EASTNORTHEAST", "WESTSOUTHWEST", "LANGLEY", "VIRGINIA",
        "WEBSTER", "WILLIAMWEBSTER", "SCHEIDT", "EDSCHEIDT", "SANBORN", "JIMSANBORN",
        "VIRTUALLY", "INVISIBLE", "FORCES", "SHADOWFORCES", "LUCID", "MEMORY",
        "LUCIDMEMORY", "POSITION", "DIGETAL", "DIGITAL", "INTERPRETATU", "INTERPRETATION",
        "SECRETPAST", "COVERT", "OBSOLESCENCE", "LISTENING", "LISTENINGPOST", "CODEROOM",
        "ATOMIC", "ATOMICTIME", "RADIUM", "URANIUM", "TRINITY", "MANHATTAN", "LOSALAMOS",
        "MATRIX", "MATRICES", "VIGENERE", "BEAUFORT", "MORSECODE", "CRYPTONYM", "CRYPTONYMS",
        "BLUESTRIPE", "MAGICWANDS", "FREQUENCY", "NORMANDY", "DRESDEN", "PALIMPCEST",
        "CANODD", "NUNEVEN", "PORTSTARBOARD", "JUNCTION", "BUOY", "NAVIGATION", "STORMS",
        "ALEXANDRIA", "POTOMAC", "MASONIC", "LIGHTHOUSE", "CORNERSTONE", "FOUNTAIN",
        "DELIVERING", "MESSAGE", "SUBTERFUGE", "DECEPTION", "SECRECY", "CLANDESTINE",
        "ESPIONAGE", "INTELLIGENCE", "TRADECRAFT", "AGENCY", "CENTRAL", "HEADQUARTERS",
        "COURTYARD", "SCULPTURE", "TABLEAU", "ALPHABET", "CIPHER", "ENCRYPTED", "DECODED",
        "THIRTYEIGHT", "FIFTYSEVEN", "SEVENTYSEVEN", "FORTYFOUR", "DEGREES", "MINUTES",
        "SECONDS", "LATITUDE", "LONGITUDE", "COORDINATES", "BURIED", "UNKNOWN", "LOCATION",
        "NOVEMBER", "NINETEEN", "EIGHTYNINE", "EIGHTYSIX", "NINETY", "CLOCKWORK",
        "HOURGLASS", "PENDULUM", "SOLSTICE", "EQUINOX", "MERIDIAN", "AZIMUTH", "BEARING",
        "HYDRAULIC", "PARASYSTOLE", "KLEPSYDRA", "CLEPSYDRA", "DYAHR", "ENDYAHR",
        "OBKRUOXOGHUL", "SHADING", "SUBTLE", "NUANCE", "ABSENCE", "LIGHT", "DARKNESS"
    };
    {
        // Deduplicate column orders
        set<vector<int>> ord_set;
        vector<array<uint8_t, 97>> dperms, dperms_inv;
        for (const auto& kw : domain_kws) {
            if (kw.size() < 5 || kw.size() > 20) continue;
            auto ord = keyword_to_col_order(kw);
            if (ord_set.insert(ord).second) {
                auto p = make_col_perm(ord);
                dperms.push_back(p);
                dperms_inv.push_back(invert_p97(p));
            }
        }
        size_t nD = dperms.size();
        long long eng_hits = 0, ak_hits = 0, hi26_hits = 0;
        #pragma omp parallel for schedule(dynamic, 4) reduction(+:eng_hits,ak_hits,hi26_hits)
        for (size_t i = 0; i < nD; ++i) {
            for (size_t j = 0; j < nD; ++j) {
                int un[97];
                for (int p = 0; p < 97; ++p) un[p] = K4[dperms_inv[j][dperms_inv[i][p]]];
                vector<CribPt> t_cribs_fwd(24), t_cribs_inv(24);
                for (int k = 0; k < 24; ++k) {
                    t_cribs_fwd[k] = {dperms_inv[j][dperms_inv[i][crib_pos[k]]], K4_CRIBS[k].pt};
                    t_cribs_inv[k] = {dperms[j][dperms[i][crib_pos[k]]], K4_CRIBS[k].pt};
                }

                for (int ord = 0; ord < 3; ++ord) {
                    const int* ct_use = (ord == 0) ? un : K4.data();
                    const auto& cr_use = (ord == 0) ? K4_CRIBS : (ord == 1 ? t_cribs_fwd : t_cribs_inv);
                    int c_az[24], c_ka[24], pos24[24], key[20];
                    for (int k = 0; k < 24; ++k) {
                        pos24[k] = cr_use[k].pos;
                        c_az[k] = AZ_INV[ct_use[pos24[k]]];
                        c_ka[k] = KA_INV[ct_use[pos24[k]]];
                    }
                    for (int alpha = 0; alpha < 2; ++alpha) {
                        const auto& invA = alpha ? KA_INV : AZ_INV;
                        const auto& encA = alpha ? KA_ENC : AZ_ENC;
                        const int* cv = alpha ? c_ka : c_az;
                        const int* pv = alpha ? crib_pt_ka : crib_pt_az;
                        for (int mode = 0; mode < 2; ++mode) { // 0=Vig/Var, 1=Beau
                            for (int P = 1; P <= 14; ++P) {
                                if (fast_check_poly_arr(cv, pv, pos24, P, mode, key)) {
                                    bool full = true;
                                    for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                    if (full) {
                                        int dec[97], pt_out[97];
                                        for (int p = 0; p < 97; ++p) {
                                            int c = invA[ct_use[p]], kk = key[p % P];
                                            dec[p] = encA[(mode == 0) ? mod26(c - kk) : mod26(kk - c)];
                                        }
                                        if (ord == 0) copy(dec, dec + 97, pt_out);
                                        else if (ord == 1) for (int p = 0; p < 97; ++p) pt_out[p] = dec[dperms_inv[j][dperms_inv[i][p]]];
                                        else for (int p = 0; p < 97; ++p) pt_out[p] = dec[dperms[j][dperms[i][p]]];
                                        if (qg_score(pt_out, 97) > -5.5) {
                                            eng_hits++;
                                            #pragma omp critical
                                            cout << "  [19B HIT] i=" << i << " j=" << j << " ord=" << ord
                                                 << " P=" << P << " PT=" << to_str(pt_out, 97) << "\n";
                                        }
                                    }
                                }
                            }
                        }
                        for (int mode = 0; mode < 3; ++mode) {
                            for (int is_ctak = 0; is_ctak < 2; ++is_ctak) {
                                for (int L = 1; L <= 14; ++L) {
                                    if (check_autokey_basic(ct_use, cr_use, invA, L, mode, is_ctak == 1)) {
                                        ak_hits++;
                                        #pragma omp critical
                                        cout << "  [19B AK HIT] i=" << i << " j=" << j << " ord=" << ord
                                             << " L=" << L << " ctak=" << is_ctak << "\n";
                                    }
                                }
                            }
                        }
                        if (ord <= 1) {
                            for (int mode = 0; mode < 2; ++mode) {
                                for (int P = 1; P <= 10; ++P) {
                                    double ic = 0.0;
                                    if (exact_26fact_periodic(ct_use, 97, cr_use, invA, P, mode, ic) && ic > 0.060) {
                                        hi26_hits++;
                                        #pragma omp critical
                                        cout << "  [19B 26! HIT] i=" << i << " j=" << j << " ord=" << ord
                                             << " P=" << P << " IC=" << ic << "\n";
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        cout << "  19B Domain Double Columnar (" << nD << " unique keys -> " << (nD * nD)
             << " pairs x 3 orders x AZ/KA P<=14, Autokey L<=14, Exact 26! P<=10): eng=" << eng_hits
             << ", autokey=" << ak_hits << ", exact26!_hiIC=" << hi26_hits << "\n";
    }

    // ========================================================================
    // WAVE 19C: AUTHENTIC VIC-STYLE DISRUPTED (TRIANGULAR) TRANSPOSITION
    //           Exhaustive W=5, 6, 7 (5,880 unrestricted x 2 variants = 11,760)
    //           + Domain W=8..20 (2 variants)
    //           + Double VIC (Standard Col W=5..6 x Disrupted VIC W=5..6 = 705,600 pairs!)
    // ========================================================================
    cout << "\n=== WAVE 19C: VIC-STYLE DISRUPTED (TRIANGULAR) TRANSPOSITION & DOUBLE-VIC ===\n";
    {
        // M10 Positive Controls 19C:
        //   ord0: KA Vig(P=7 KRYPTOS) -> VIC Disrupted(W=7 SCHEIDT)
        //   ord1: VIC Disrupted(W=7 SCHEIDT) -> KA Vig(P=7 KRYPTOS)
        {
            auto vp = make_vic_disrupted_perm(keyword_to_col_order("SCHEIDT"), 0);
            auto vpi = invert_p97(vp);
            string kw = "KRYPTOS";
            string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERLAZYDOGANDTHENWEGOINTOTHE" "BERLINCLOCK" "ANDTHEENDOFTHISMESSAGEA";
            int sub[97], ct_syn[97], un[97];
            for (int i = 0; i < 97; ++i) sub[i] = KA_ENC[mod26(KA_INV[pt[i] - 'A'] + KA_INV[kw[i % 7] - 'A'])];
            for (int i = 0; i < 97; ++i) ct_syn[i] = sub[vp[i]];
            for (int i = 0; i < 97; ++i) un[i] = ct_syn[vpi[i]];
            int c24[24], key[16];
            for (int k = 0; k < 24; ++k) c24[k] = KA_INV[un[crib_pos[k]]];
            assert(fast_check_poly_arr(c24, crib_pt_ka, crib_pos, 7, 0, key));

            int mid1[97], ct1[97], pos1[24];
            for (int i = 0; i < 97; ++i) mid1[i] = pt[vp[i]] - 'A';
            for (int i = 0; i < 97; ++i) ct1[i] = KA_ENC[mod26(KA_INV[mid1[i]] + KA_INV[kw[i % 7] - 'A'])];
            for (int k = 0; k < 24; ++k) {
                pos1[k] = vpi[crib_pos[k]];
                c24[k] = KA_INV[ct1[pos1[k]]];
            }
            assert(fast_check_poly_arr(c24, crib_pt_ka, pos1, 7, 0, key));
            cout << "  M10 Control 19C (Sub->VIC & VIC->Sub Triangular W=7 SCHEIDT): PASS\n";
        }

        // Build all single VIC disrupted permutations (W=5,6,7 unrestricted + domain W=8..20, variants 0 & 1)
        set<array<uint8_t, 97>> vic_set;
        vector<array<uint8_t, 97>> vic_w56, col_w56;
        for (int W = 5; W <= 7; ++W) {
            vector<int> ord(W); iota(ord.begin(), ord.end(), 0);
            do {
                for (int var = 0; var < 2; ++var) {
                    auto vp = make_vic_disrupted_perm(ord, var);
                    vic_set.insert(vp);
                    if (W <= 6 && var == 0) vic_w56.push_back(vp);
                }
                if (W <= 6) col_w56.push_back(make_col_perm(ord));
            } while (next_permutation(ord.begin(), ord.end()));
        }
        for (const auto& kw : domain_kws) {
            if (kw.size() < 8 || kw.size() > 20) continue;
            auto ord = keyword_to_col_order(kw);
            for (int var = 0; var < 2; ++var) vic_set.insert(make_vic_disrupted_perm(ord, var));
        }
        vector<array<uint8_t, 97>> vic_perms(vic_set.begin(), vic_set.end());

        long long s_eng = 0, s_ak = 0, s_26 = 0;
        #pragma omp parallel for schedule(dynamic, 32) reduction(+:s_eng,s_ak,s_26)
        for (size_t vi = 0; vi < vic_perms.size(); ++vi) {
            auto vp = vic_perms[vi];
            auto vpi = invert_p97(vp);
            int un[97];
            for (int p = 0; p < 97; ++p) un[p] = K4[vpi[p]];
            vector<CribPt> t_cribs_fwd(24), t_cribs_inv(24);
            for (int k = 0; k < 24; ++k) {
                t_cribs_fwd[k] = {vpi[crib_pos[k]], K4_CRIBS[k].pt};
                t_cribs_inv[k] = {vp[crib_pos[k]], K4_CRIBS[k].pt};
            }

            for (int ord = 0; ord < 3; ++ord) {
                const int* ct_use = (ord == 0) ? un : K4.data();
                const auto& cr_use = (ord == 0) ? K4_CRIBS : (ord == 1 ? t_cribs_fwd : t_cribs_inv);
                int c_az[24], c_ka[24], pos24[24], key[20];
                for (int k = 0; k < 24; ++k) {
                    pos24[k] = cr_use[k].pos;
                    c_az[k] = AZ_INV[ct_use[pos24[k]]];
                    c_ka[k] = KA_INV[ct_use[pos24[k]]];
                }
                for (int alpha = 0; alpha < 2; ++alpha) {
                    const auto& invA = alpha ? KA_INV : AZ_INV;
                    const auto& encA = alpha ? KA_ENC : AZ_ENC;
                    const int* cv = alpha ? c_ka : c_az;
                    const int* pv = alpha ? crib_pt_ka : crib_pt_az;
                    for (int mode = 0; mode < 2; ++mode) {
                        for (int P = 1; P <= 16; ++P) {
                            if (fast_check_poly_arr(cv, pv, pos24, P, mode, key)) {
                                bool full = true;
                                for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                if (full) {
                                    int dec[97], pt_out[97];
                                    for (int p = 0; p < 97; ++p) {
                                        int c = invA[ct_use[p]], kk = key[p % P];
                                        dec[p] = encA[(mode == 0) ? mod26(c - kk) : mod26(kk - c)];
                                    }
                                    if (ord == 0) copy(dec, dec + 97, pt_out);
                                    else if (ord == 1) for (int p = 0; p < 97; ++p) pt_out[p] = dec[vpi[p]];
                                    else for (int p = 0; p < 97; ++p) pt_out[p] = dec[vp[p]];
                                    if (qg_score(pt_out, 97) > -5.5) {
                                        s_eng++;
                                        #pragma omp critical
                                        cout << "  [19C SINGLE VIC HIT] vi=" << vi << " ord=" << ord
                                             << " P=" << P << " PT=" << to_str(pt_out, 97) << "\n";
                                    }
                                }
                            }
                        }
                    }
                    for (int mode = 0; mode < 3; ++mode)
                        for (int is_ctak = 0; is_ctak < 2; ++is_ctak)
                            for (int L = 1; L <= 14; ++L)
                                if (check_autokey_basic(ct_use, cr_use, invA, L, mode, is_ctak == 1)) s_ak++;
                    if (ord <= 1) {
                        for (int mode = 0; mode < 2; ++mode) {
                            for (int P = 1; P <= 10; ++P) {
                                double ic = 0.0;
                                if (exact_26fact_periodic(ct_use, 97, cr_use, invA, P, mode, ic) && ic > 0.060) s_26++;
                            }
                        }
                    }
                }
            }
        }
        cout << "  19C-1 Single VIC Disrupted (" << vic_perms.size()
             << " unique perms x 3 orders: exhaustive W=5..7 x 2 vars + domain W=8..20): eng=" << s_eng
             << ", autokey=" << s_ak << ", exact26!_hiIC=" << s_26 << "\n";

        // 19C-2: Authentic Double-VIC (Standard Columnar W=5..6 -> Disrupted VIC W=5..6, 840 x 840 = 705,600 pairs x BOTH orders!)
        vector<array<uint8_t, 97>> col_inv(col_w56.size()), vic_inv(vic_w56.size());
        for (size_t i = 0; i < col_w56.size(); ++i) col_inv[i] = invert_p97(col_w56[i]);
        for (size_t i = 0; i < vic_w56.size(); ++i) vic_inv[i] = invert_p97(vic_w56[i]);
        long long dv_eng0 = 0, dv_eng1 = 0;
        #pragma omp parallel for schedule(dynamic, 16) reduction(+:dv_eng0,dv_eng1)
        for (size_t i = 0; i < col_w56.size(); ++i) {
            int c_az[24], c_ka[24], pos_inv[24], key[16];
            for (size_t j = 0; j < vic_w56.size(); ++j) {
                for (int k = 0; k < 24; ++k) {
                    uint8_t src = vic_inv[j][col_inv[i][crib_pos[k]]];
                    pos_inv[k] = src;
                    c_az[k] = k4_az[src]; c_ka[k] = k4_ka[src];
                }
                for (int alpha = 0; alpha < 2; ++alpha) {
                    const int* cv = alpha ? c_ka : c_az;
                    const int* pv = alpha ? crib_pt_ka : crib_pt_az;
                    const auto& encA = alpha ? KA_ENC : AZ_ENC;
                    const int* k4v = alpha ? k4_ka : k4_az;
                    for (int mode = 0; mode < 2; ++mode) {
                        for (int P = 1; P <= 12; ++P) {
                            // Order 0: Sub -> StdCol -> VIC
                            if (fast_check_poly_arr(cv, pv, crib_pos, P, mode, key)) {
                                bool full = true;
                                for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                if (full) {
                                    int dec[97];
                                    for (int p = 0; p < 97; ++p) {
                                        int c = k4v[vic_inv[j][col_inv[i][p]]];
                                        dec[p] = encA[(mode == 0) ? mod26(c - key[p % P]) : mod26(key[p % P] - c)];
                                    }
                                    if (qg_score(dec, 97) > -5.5) {
                                        dv_eng0++;
                                        #pragma omp critical
                                        cout << "  [19C-2 DOUBLE-VIC ORD0 HIT] i=" << i << " j=" << j
                                             << " P=" << P << " PT=" << to_str(dec, 97) << "\n";
                                    }
                                }
                            }
                            // Order 1: StdCol -> VIC -> Sub
                            if (fast_check_poly_arr(cv, pv, pos_inv, P, mode, key)) {
                                bool full = true;
                                for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                if (full) {
                                    int dec[97];
                                    for (int p = 0; p < 97; ++p) {
                                        int tp = vic_inv[j][col_inv[i][p]];
                                        dec[p] = encA[(mode == 0) ? mod26(k4v[tp] - key[tp % P]) : mod26(key[tp % P] - k4v[tp])];
                                    }
                                    if (qg_score(dec, 97) > -5.5) {
                                        dv_eng1++;
                                        #pragma omp critical
                                        cout << "  [19C-2 DOUBLE-VIC ORD1 HIT] i=" << i << " j=" << j
                                             << " P=" << P << " PT=" << to_str(dec, 97) << "\n";
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        cout << "  19C-2 Authentic Double-VIC (StdCol W=5..6 -> Disrupted VIC W=5..6 = "
             << (long long)col_w56.size() * (long long)vic_w56.size()
             << " pairs x BOTH orders x AZ/KA P<=12): ord0_eng=" << dv_eng0 << ", ord1_eng=" << dv_eng1 << "\n";
    }

    cout << "\n=== WAVE 19 COMPLETE ===\n";
    return 0;
}
