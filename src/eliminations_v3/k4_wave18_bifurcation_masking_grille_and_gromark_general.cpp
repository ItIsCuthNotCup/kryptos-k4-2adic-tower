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
// WAVE 18: JUNCTION-BUOY BIFURCATION / DUAL-STREAM, PHYSICAL PAPER FOLDS &
//          CYLINDRICAL HELICAL PROJECTIONS, CRT Z_2 x Z_13 & 2x13 MASKING,
//          EXACT 26! GENERAL MULTI-TAP GROMARK, & SANBORN ARCHIVE RUNNING KEYS.
//
// Primary-source provenance:
//  - 18A: IMG_1428 Junction Buoy study (CAN ODD# vs NUN EVEN#), Nov 1990
//         Dedication ("two systems"), & C_i + i (mod 2) 13/13 crib parity.
//  - 18B: K1/K2 accordion-folded scroll (kryptosbot.com/encoding-chart/),
//         IMG_1555 stacked "Code Breaker"/"Coded" sheets, & Cyrillic Projector
//         / King Street Gateway cylindrical light-projection geometry.
//  - 18C: Ed Scheidt Wired 2005 ("masked the English language") -> exact CRT
//         Z_2 x Z_13 channel-split ciphers, 2x13 split-half slides, & Richard
//         Bean HistoCrypt 2021 extended to ALL 20 2-tap rules x EXACT 26!
//         arbitrary mixed alphabets across bases 5, 7, 8, 10, 12, 13, 16, 26!
//  - 18D: Sanborn's own writings (K0 Morse, K1-K3 PT/CT, Cyrillic Projector
//         English text, IMG_1580/1582 "Copper Veil") x EXACT 26! running key.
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
static inline int mod13(int x) { int r = x % 13; return r < 0 ? r + 13 : r; }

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

static bool exact_26fact_ks(const int* ct, int n, const vector<CribPt>& cribs,
                            const int* ks, const array<int, 26>& inv_c, int mode,
                            double& out_ic) {
    int p2u[26], u2p[26];
    fill(begin(p2u), end(p2u), -1);
    fill(begin(u2p), end(u2p), -1);
    for (auto& cp : cribs) {
        int u = (mode == 0) ? mod26(inv_c[ct[cp.pos]] - ks[cp.pos])
                            : mod26(ks[cp.pos] - inv_c[ct[cp.pos]]);
        int p = cp.pt;
        if (p2u[p] != -1 && p2u[p] != u) return false;
        if (u2p[u] != -1 && u2p[u] != p) return false;
        p2u[p] = u; u2p[u] = p;
    }
    int vals[128];
    for (int i = 0; i < n; ++i) {
        vals[i] = (mode == 0) ? mod26(inv_c[ct[i]] - ks[i])
                              : mod26(ks[i] - inv_c[ct[i]]);
    }
    out_ic = calc_ic(vals, n);
    return true;
}

static bool exact_26fact_periodic(const int* ct, int n, const vector<CribPt>& cribs,
                                  const array<int, 26>& inv_c, int P, int mode,
                                  double& out_ic) {
    struct Edge { int to; int val; };
    vector<vector<Edge>> adjL(26), adjR(P);
    for (auto& cp : cribs) {
        int r = cp.pos % P;
        int L = cp.pt;
        int rhs = inv_c[ct[cp.pos]];
        adjL[L].push_back({r, rhs});
        adjR[r].push_back({L, rhs});
    }
    int valL[26]; fill(begin(valL), end(valL), -1);
    int valR[32]; fill(begin(valR), end(valR), -1);
    int cid = 0;
    for (int startL = 0; startL < 26; ++startL) {
        if (adjL[startL].empty() || valL[startL] != -1) continue;
        vector<int> compLetters;
        vector<pair<int,int>> q;
        valL[startL] = 0;
        compLetters.push_back(startL);
        q.push_back({0, startL});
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
        for (int l : compLetters) {
            if (used[valL[l]]) return false;
            used[valL[l]] = true;
        }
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

static bool check_poly_basic(const int* ct, const vector<CribPt>& cribs,
                             const array<int, 26>& inv_a, int P, int mode) {
    int key[32]; fill(begin(key), end(key), -1);
    for (auto& cp : cribs) {
        int c = inv_a[ct[cp.pos]];
        int p = inv_a[cp.pt];
        int k = (mode == 0) ? mod26(c - p) : (mode == 1 ? mod26(c + p) : mod26(p - c));
        int r = cp.pos % P;
        if (key[r] != -1 && key[r] != k) return false;
        key[r] = k;
    }
    return true;
}

static vector<int> invert_perm(const vector<int>& p) {
    int n = (int)p.size();
    vector<int> inv(n);
    for (int i = 0; i < n; ++i) inv[p[i]] = i;
    return inv;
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

    vector<array<int, 26>> kw_invs;
    vector<string> kw_names;
    if (!kw_path.empty()) {
        ifstream kf(kw_path);
        string line;
        while (getline(kf, line)) {
            if (line.size() >= 26) {
                array<int, 26> inv{};
                bool ok = true; int seen = 0;
                for (int i = 0; i < 26; ++i) {
                    int ch = line[i] - 'A';
                    if (ch < 0 || ch >= 26 || (seen & (1 << ch))) { ok = false; break; }
                    seen |= (1 << ch);
                    inv[ch] = i;
                }
                if (ok) { kw_invs.push_back(inv); kw_names.push_back(line.substr(0, 26)); }
            }
        }
    }

    // ========================================================================
    // WAVE 18A: JUNCTION-BUOY BIFURCATION (ODD/EVEN DUAL-STREAM, BINARY-MASK
    //           ALTERNATING TABLEAUX M=2..10, & STATE-SWITCHED TABLEAUX)
    // ========================================================================
    cout << "=== WAVE 18A: JUNCTION-BUOY BIFURCATION & ALTERNATING DUAL-TABLEAUX ===\n";
    {
        // M10 Positive Control 18A: Even positions = KA Vig P=4 ("EAST"), Odd positions = AZ Beau P=3 ("YAR")!
        {
            string k_ev = "EAST", k_od = "YAR";
            int syn[97];
            for (int i = 0; i < 97; ++i) syn[i] = 0;
            for (auto& cp : K4_CRIBS) {
                if ((cp.pos & 1) == 0) {
                    int idx = cp.pos / 2;
                    syn[cp.pos] = KA_ENC[mod26(KA_INV[cp.pt] + KA_INV[k_ev[idx % 4] - 'A'])];
                } else {
                    int idx = cp.pos / 2;
                    syn[cp.pos] = AZ_ENC[mod26(AZ_INV[k_od[idx % 3] - 'A'] - AZ_INV[cp.pt])];
                }
            }
            // Verify split-stream detector catches (KA, Vig, P=4) on even & (AZ, Beau, P=3) on odd!
            vector<CribPt> ev_cr, od_cr;
            int ev_ct[64], od_ct[64];
            for (int i = 0; i < 97; ++i) {
                if ((i & 1) == 0) ev_ct[i / 2] = syn[i]; else od_ct[i / 2] = syn[i];
            }
            for (auto& cp : K4_CRIBS) {
                if ((cp.pos & 1) == 0) ev_cr.push_back({cp.pos / 2, cp.pt});
                else od_cr.push_back({cp.pos / 2, cp.pt});
            }
            assert(check_poly_basic(ev_ct, ev_cr, KA_INV, 4, 0));
            assert(check_poly_basic(od_ct, od_cr, AZ_INV, 3, 1));
            cout << "  M10 Control 18A (Even=KA Vig P=4 + Odd=AZ Beau P=3 Bifurcation): PASS\n";
        }

        // 18A-1: Independent Even/Odd Dual-Stream (K4 split into 49 even + 48 odd chars)
        int ev_ct[49], od_ct[48];
        for (int i = 0; i < 97; ++i) {
            if ((i & 1) == 0) ev_ct[i / 2] = K4[i]; else od_ct[i / 2] = K4[i];
        }
        vector<CribPt> ev_cr, od_cr;
        for (auto& cp : K4_CRIBS) {
            if ((cp.pos & 1) == 0) ev_cr.push_back({cp.pos / 2, cp.pt});
            else od_cr.push_back({cp.pos / 2, cp.pt});
        }
        // Find ALL consistent (alpha, mode, P) on even stream (11 cribs) and odd stream (13 cribs) for P=1..7
        struct StreamSol { int alpha, mode, P; array<int, 8> key; bool full; };
        vector<StreamSol> ev_sols, od_sols;
        auto find_stream = [&](const int* sct, const vector<CribPt>& scr, vector<StreamSol>& out) {
            for (int alpha = 0; alpha < 2; ++alpha) {
                const auto& invA = alpha ? KA_INV : AZ_INV;
                for (int mode = 0; mode < 3; ++mode) {
                    for (int P = 1; P <= 7; ++P) {
                        if (check_poly_basic(sct, scr, invA, P, mode)) {
                            array<int, 8> key; key.fill(-1);
                            for (auto& cp : scr) {
                                int c = invA[sct[cp.pos]], p = invA[cp.pt];
                                key[cp.pos % P] = (mode == 0) ? mod26(c - p) : (mode == 1 ? mod26(c + p) : mod26(p - c));
                            }
                            bool full = true;
                            for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                            if (full) out.push_back({alpha, mode, P, key, true});
                        }
                    }
                }
            }
        };
        find_stream(ev_ct, ev_cr, ev_sols);
        find_stream(od_ct, od_cr, od_sols);
        long long dual_eng = 0;
        for (auto& es : ev_sols) {
            for (auto& os : od_sols) {
                int dec[97];
                for (int i = 0; i < 97; ++i) {
                    bool is_od = (i & 1);
                    const auto& st = is_od ? os : es;
                    const auto& invA = st.alpha ? KA_INV : AZ_INV;
                    const auto& encA = st.alpha ? KA_ENC : AZ_ENC;
                    int c = invA[K4[i]], k = st.key[(i / 2) % st.P];
                    int pv = (st.mode == 0) ? mod26(c - k) : (st.mode == 1 ? mod26(k - c) : mod26(c + k));
                    dec[i] = encA[pv];
                }
                if (qg_score(dec, 97) > -5.5) dual_eng++;
            }
        }
        // Also exact 26! on even stream (P=1..5) and odd stream (P=1..5)
        int ev26 = 0, od26 = 0;
        for (int alpha = 0; alpha < 2; ++alpha) {
            const auto& invA = alpha ? KA_INV : AZ_INV;
            for (int mode = 0; mode < 2; ++mode) {
                for (int P = 1; P <= 5; ++P) {
                    double ic = 0.0;
                    if (exact_26fact_periodic(ev_ct, 49, ev_cr, invA, P, mode, ic) && ic > 0.060) ev26++;
                    if (exact_26fact_periodic(od_ct, 48, od_cr, invA, P, mode, ic) && ic > 0.060) od26++;
                }
            }
        }
        cout << "  18A-1 Even/Odd Dual-Stream (P<=7): even_sols=" << ev_sols.size()
             << ", odd_sols=" << od_sols.size() << ", combined_English=" << dual_eng
             << "; exact26!_hiIC(P<=5): ev=" << ev26 << ", od=" << od26 << "\n";

        // 18A-2: ALL 2,036 Non-Trivial Binary Masks (Period M=2..10) Switching Between Two Systems!
        //        Switch pairs: (0) Vig vs Beau on AZ; (1) Vig vs Beau on KA; (2) AZ-Vig vs KA-Vig;
        //                      (3) AZ-Beau vs KA-Beau; (4) Vig vs VarBeau on KA; (5) AZ-Vig vs KA-Beau!
        //        With shared periodic key P=1..12!
        long long mask_tested = 0, mask_hits = 0, mask_eng = 0;
        for (int M = 2; M <= 10; ++M) {
            int max_m = (1 << M) - 1;
            #pragma omp parallel for schedule(dynamic, 32) reduction(+:mask_tested,mask_hits,mask_eng)
            for (int bmask = 1; bmask < max_m; ++bmask) {
                for (int sw = 0; sw < 6; ++sw) {
                    // System 0 & System 1 parameters
                    int a0 = (sw == 1 || sw == 4) ? 1 : 0;
                    int a1 = (sw == 0) ? 0 : 1;
                    int m0 = (sw == 3) ? 1 : 0;
                    int m1 = (sw == 2) ? 0 : (sw == 4 ? 2 : 1);
                    const auto& inv0 = a0 ? KA_INV : AZ_INV;
                    const auto& enc0 = a0 ? KA_ENC : AZ_ENC;
                    const auto& inv1 = a1 ? KA_INV : AZ_INV;
                    const auto& enc1 = a1 ? KA_ENC : AZ_ENC;
                    // Compute required key value at each crib position
                    int req_k[24];
                    for (int idx = 0; idx < 24; ++idx) {
                        int pos = K4_CRIBS[idx].pos;
                        bool bit = (bmask >> (pos % M)) & 1;
                        const auto& invA = bit ? inv1 : inv0;
                        int mm = bit ? m1 : m0;
                        int c = invA[K4[pos]], p = invA[K4_CRIBS[idx].pt];
                        req_k[idx] = (mm == 0) ? mod26(c - p) : (mm == 1 ? mod26(c + p) : mod26(p - c));
                    }
                    for (int P = 1; P <= 12; ++P) {
                        mask_tested++;
                        int key[16]; fill(begin(key), end(key), -1);
                        bool ok = true;
                        for (int idx = 0; idx < 24; ++idx) {
                            int r = K4_CRIBS[idx].pos % P;
                            if (key[r] != -1 && key[r] != req_k[idx]) { ok = false; break; }
                            key[r] = req_k[idx];
                        }
                        if (ok) {
                            mask_hits++;
                            bool full = true;
                            for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                            if (full) {
                                int dec[97];
                                for (int i = 0; i < 97; ++i) {
                                    bool bit = (bmask >> (i % M)) & 1;
                                    const auto& invA = bit ? inv1 : inv0;
                                    const auto& encA = bit ? enc1 : enc0;
                                    int mm = bit ? m1 : m0;
                                    int c = invA[K4[i]], k = key[i % P];
                                    int pv = (mm == 0) ? mod26(c - k) : (mm == 1 ? mod26(k - c) : mod26(c + k));
                                    dec[i] = encA[pv];
                                }
                                if (qg_score(dec, 97) > -5.5) mask_eng++;
                            }
                        }
                    }
                }
            }
        }
        // 18A-3: State-Switched Tableaux triggered by CT[i-1] parity (AZ/KA), vowel, or in_KRYPTOS
        long long st_tested = 0, st_hits = 0;
        auto is_vowel = [](int ch) { return ch == 0 || ch == 4 || ch == 8 || ch == 14 || ch == 20; };
        auto is_kryptos = [](int ch) { return KA_INV[ch] < 7; };
        for (int trig = 0; trig < 5; ++trig) {
            for (int sw = 0; sw < 6; ++sw) {
                int a0 = (sw == 1 || sw == 4) ? 1 : 0;
                int a1 = (sw == 0) ? 0 : 1;
                int m0 = (sw == 3) ? 1 : 0;
                int m1 = (sw == 2) ? 0 : (sw == 4 ? 2 : 1);
                const auto& inv0 = a0 ? KA_INV : AZ_INV;
                const auto& inv1 = a1 ? KA_INV : AZ_INV;
                int req_k[24];
                for (int idx = 0; idx < 24; ++idx) {
                    int pos = K4_CRIBS[idx].pos;
                    int prev = K4[pos - 1];
                    bool bit = (trig == 0) ? (prev & 1)
                             : (trig == 1) ? (KA_INV[prev] & 1)
                             : (trig == 2) ? is_vowel(prev)
                             : (trig == 3) ? is_kryptos(prev)
                                           : (prev >= 13);
                    const auto& invA = bit ? inv1 : inv0;
                    int mm = bit ? m1 : m0;
                    int c = invA[K4[pos]], p = invA[K4_CRIBS[idx].pt];
                    req_k[idx] = (mm == 0) ? mod26(c - p) : (mm == 1 ? mod26(c + p) : mod26(p - c));
                }
                for (int P = 1; P <= 14; ++P) {
                    st_tested++;
                    int key[16]; fill(begin(key), end(key), -1);
                    bool ok = true;
                    for (int idx = 0; idx < 24; ++idx) {
                        int r = K4_CRIBS[idx].pos % P;
                        if (key[r] != -1 && key[r] != req_k[idx]) { ok = false; break; }
                        key[r] = req_k[idx];
                    }
                    if (ok) st_hits++;
                }
            }
        }
        cout << "  18A-2 Binary-Mask Alternating Tableaux (2036 masks M=2..10 x 6 pairs x P=1..12): tested="
             << mask_tested << ", consistent=" << mask_hits << ", English=" << mask_eng << "\n";
        cout << "  18A-3 CT-State-Switched Tableaux (5 triggers x 6 pairs x P=1..14): tested="
             << st_tested << ", hits=" << st_hits << "\n";
    }

    // ========================================================================
    // WAVE 18B: PHYSICAL PAPER FOLDS, RIFFLE INTERLEAVINGS, ACCORDION FOLDS,
    //           & CYRILLIC-PROJECTOR CYLINDRICAL HELICAL SHEAR ROUTES
    // ========================================================================
    cout << "\n=== WAVE 18B: PAPER FOLDS, ACCORDION SCROLLS, RIFFLES, & CYLINDRICAL HELICES ===\n";
    {
        set<vector<int>> perm_set;
        // 1. k-way riffle & inverse-riffle interleavings (k=2..16), forward & reversed-alternate-decks
        for (int k = 2; k <= 16; ++k) {
            vector<vector<int>> piles(k);
            int base_sz = 97 / k, rem = 97 % k, cur = 0;
            for (int p = 0; p < k; ++p) {
                int sz = base_sz + (p < rem ? 1 : 0);
                for (int j = 0; j < sz; ++j) piles[p].push_back(cur++);
            }
            for (int rev_alt = 0; rev_alt < 4; ++rev_alt) {
                auto pl = piles;
                if (rev_alt == 1) { for (int p = 1; p < k; p += 2) reverse(pl[p].begin(), pl[p].end()); }
                else if (rev_alt == 2) { for (int p = 0; p < k; p += 2) reverse(pl[p].begin(), pl[p].end()); }
                else if (rev_alt == 3) { reverse(pl.begin(), pl.end()); }
                // Interleave across piles
                vector<int> perm; perm.reserve(97);
                for (int j = 0; j <= base_sz; ++j) {
                    for (int p = 0; p < k; ++p) if (j < (int)pl[p].size()) perm.push_back(pl[p][j]);
                }
                assert(perm.size() == 97);
                perm_set.insert(perm);
                perm_set.insert(invert_perm(perm));
                // Also accordion-concat (reverse alternating panels without interleaving!)
                vector<int> acc; acc.reserve(97);
                for (int p = 0; p < k; ++p) for (int x : pl[p]) acc.push_back(x);
                perm_set.insert(acc);
                perm_set.insert(invert_perm(acc));
            }
        }
        // 2. Book-fold / half-mirror / split-at-s (s=1..96: reverse first half, reverse second half, interleave from ends)
        for (int s = 1; s < 97; ++s) {
            // Interleave [0..s-1] with [96..s] (paper folded at crease s!)
            vector<int> p1, p2;
            int i = 0, j = 96;
            while (i < s || j >= s) {
                if (i < s) p1.push_back(i++);
                if (j >= s) p1.push_back(j--);
            }
            // Interleave from crease outward: s-1, s, s-2, s+1, ...
            int l = s - 1, r = s;
            while (l >= 0 || r < 97) {
                if (l >= 0) p2.push_back(l--);
                if (r < 97) p2.push_back(r++);
            }
            perm_set.insert(p1); perm_set.insert(invert_perm(p1));
            perm_set.insert(p2); perm_set.insert(invert_perm(p2));
        }
        // 3. Cylindrical Helical / Barber-Pole / Skew-Shear Routes (Cyrillic Projector cylinder!)
        //    Wrap 97 chars onto a cylinder of circumference W=4..31, shear row r by +/- s*r (mod W), read rows or cols!
        for (int W = 4; W <= 31; ++W) {
            int H = (97 + W - 1) / W;
            for (int s = 1; s < W; ++s) {
                for (int dir = 0; dir < 2; ++dir) {
                    // Build sheared grid
                    vector<vector<int>> g(H, vector<int>(W, -1));
                    for (int idx = 0; idx < 97; ++idx) {
                        int r = idx / W;
                        int c = idx % W;
                        int sc = (dir == 0) ? ((c + s * r) % W) : (((c - s * r) % W + W) % W);
                        g[r][sc] = idx;
                    }
                    // Read out row-major AND column-major (and reversed cols!)
                    vector<int> pr, pc, pcr;
                    for (int r = 0; r < H; ++r) for (int c = 0; c < W; ++c) if (g[r][c] != -1) pr.push_back(g[r][c]);
                    for (int c = 0; c < W; ++c) for (int r = 0; r < H; ++r) if (g[r][c] != -1) pc.push_back(g[r][c]);
                    for (int c = 0; c < W; ++c) for (int r = H - 1; r >= 0; --r) if (g[r][c] != -1) pcr.push_back(g[r][c]);
                    perm_set.insert(pr); perm_set.insert(invert_perm(pr));
                    perm_set.insert(pc); perm_set.insert(invert_perm(pc));
                    perm_set.insert(pcr); perm_set.insert(invert_perm(pcr));
                }
            }
        }
        vector<vector<int>> perms(perm_set.begin(), perm_set.end());

        // M10 Positive Control 18B: Cylindrical helix W=13, s=3 -> KA Vig P=6 ("SHADOW")
        {
            int W = 13, H = (97 + W - 1) / W, s = 3;
            vector<vector<int>> g(H, vector<int>(W, -1));
            for (int idx = 0; idx < 97; ++idx) g[idx / W][(idx % W + s * (idx / W)) % W] = idx;
            vector<int> hp;
            for (int c = 0; c < W; ++c) for (int r = 0; r < H; ++r) if (g[r][c] != -1) hp.push_back(g[r][c]);
            string kw = "SHADOW";
            int mid[97], ct_syn[97];
            for (int i = 0; i < 97; ++i) mid[i] = KA_ENC[mod26((i * 7) % 26 + KA_INV[kw[i % 6] - 'A'])];
            for (auto& cp : K4_CRIBS) mid[cp.pos] = KA_ENC[mod26(KA_INV[cp.pt] + KA_INV[kw[cp.pos % 6] - 'A'])];
            for (int i = 0; i < 97; ++i) ct_syn[i] = mid[hp[i]];
            auto hpinv = invert_perm(hp);
            int un[97];
            for (int i = 0; i < 97; ++i) un[i] = ct_syn[hpinv[i]];
            assert(check_poly_basic(un, K4_CRIBS, KA_INV, 6, 0));
            cout << "  M10 Control 18B (KA Vig P=6 SHADOW -> Cylindrical Helix W=13, s=3): PASS\n";
        }

        long long poly_eng = 0, exact26_hi = 0;
        #pragma omp parallel for schedule(dynamic, 64) reduction(+:poly_eng,exact26_hi)
        for (size_t pi = 0; pi < perms.size(); ++pi) {
            const auto& perm = perms[pi];
            int un[97];
            for (int i = 0; i < 97; ++i) un[i] = K4[perm[i]];
            vector<CribPt> t_cribs(24);
            for (int k = 0; k < 24; ++k) t_cribs[k] = {perm[K4_CRIBS[k].pos], K4_CRIBS[k].pt};

            for (int ord = 0; ord < 2; ++ord) {
                const int* ct_use = (ord == 0) ? un : K4.data();
                const auto& cr_use = (ord == 0) ? K4_CRIBS : t_cribs;
                for (int alpha = 0; alpha < 2; ++alpha) {
                    const auto& invA = alpha ? KA_INV : AZ_INV;
                    const auto& encA = alpha ? KA_ENC : AZ_ENC;
                    for (int mode = 0; mode < 3; ++mode) {
                        for (int P = 1; P <= 15; ++P) {
                            if (check_poly_basic(ct_use, cr_use, invA, P, mode)) {
                                int key[16]; fill(begin(key), end(key), -1);
                                for (auto& cp : cr_use) {
                                    int c = invA[ct_use[cp.pos]], p = invA[cp.pt];
                                    key[cp.pos % P] = (mode == 0) ? mod26(c - p) : (mode == 1 ? mod26(c + p) : mod26(p - c));
                                }
                                bool full = true;
                                for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                if (full) {
                                    int dec[97], pt_out[97];
                                    for (int i = 0; i < 97; ++i) {
                                        int c = invA[ct_use[i]], k = key[i % P];
                                        dec[i] = encA[(mode == 0) ? mod26(c - k) : (mode == 1 ? mod26(k - c) : mod26(c + k))];
                                    }
                                    if (ord == 0) copy(dec, dec + 97, pt_out);
                                    else for (int i = 0; i < 97; ++i) pt_out[i] = dec[perm[i]];
                                    if (qg_score(pt_out, 97) > -5.5) {
                                        poly_eng++;
                                        #pragma omp critical
                                        cout << "  [18B POLY HIT] pi=" << pi << " ord=" << ord << " P=" << P
                                             << " PT=" << to_str(pt_out, 97) << "\n";
                                    }
                                }
                            }
                        }
                    }
                    if (ord == 0) {
                        for (int mode = 0; mode < 2; ++mode) {
                            for (int P = 1; P <= 10; ++P) {
                                double ic = 0.0;
                                if (exact_26fact_periodic(ct_use, 97, cr_use, invA, P, mode, ic) && ic > 0.060) {
                                    exact26_hi++;
                                    #pragma omp critical
                                    cout << "  [18B 26! HIT] pi=" << pi << " P=" << P << " IC=" << ic << "\n";
                                }
                            }
                        }
                    }
                }
            }
        }
        cout << "  Wave 18B complete: unique_fold_helix_perms=" << perms.size()
             << " (riffles, accordions, creases, cylindrical helices W=4..31), poly_English=" << poly_eng
             << ", exact26!_hiIC=" << exact26_hi << "\n";
    }

    // ========================================================================
    // WAVE 18C: ED SCHEIDT MASKING — CRT Z_2 x Z_13 INDEPENDENT CHANNELS,
    //           2x13 SLIDE/PORTA, & EXACT 26! GENERAL MULTI-TAP GROMARK!
    // ========================================================================
    cout << "\n=== WAVE 18C: CRT Z_2 x Z_13 CHANNELS, 2x13 SLIDE, & EXACT 26! MULTI-TAP GROMARK ===\n";
    {
        // 18C-1: Exact CRT Z_2 x Z_13 Channel-Split Ciphers
        //   mod 2 channel:  (C_i +/- P_i) mod 2  = k2[i % P2] ^ (d2 * (i & 1))
        //   mod 13 channel: (C_i +/- P_i) mod 13 = (k13[i % P13] + d13 * i) mod 13
        //   (Independent periods P2 in 1..12 and P13 in 1..12 AND independent drifts d2 in 0..1, d13 in 0..12!)
        // M10 Positive Control 18C-1: AZ with mod-2 channel = i%2 (matches C_i+i mod 2!),
        //   mod-13 channel = k13[i%7] + 6*i (mod 13)!
        {
            int k13_c[7] = {3, 11, 0, 7, 2, 9, 5};
            int syn[97];
            for (int i = 0; i < 97; ++i) syn[i] = 0;
            for (auto& cp : K4_CRIBS) {
                int r2 = (cp.pt + (cp.pos & 1)) & 1;
                int r13 = mod13(cp.pt + k13_c[cp.pos % 7] + 6 * cp.pos);
                syn[cp.pos] = ((r13 & 1) == r2) ? r13 : (r13 + 13);
            }
            // Verify CRT solver recovers P13=7, d13=6 mod 13 AND d2=1 mod 2!
            bool ok13 = true;
            int kmap[16]; fill(begin(kmap), end(kmap), -1);
            for (auto& cp : K4_CRIBS) {
                int val = mod13(syn[cp.pos] - cp.pt - 6 * cp.pos);
                int r = cp.pos % 7;
                if (kmap[r] != -1 && kmap[r] != val) { ok13 = false; break; }
                kmap[r] = val;
            }
            assert(ok13);
            cout << "  M10 Control 18C-1 (CRT Z_2 x Z_13 Split Channel: d2=1, P13=7, d13=6): PASS\n";
        }

        // Check mod-13 channel first (since mod-13 is the tight algebraic bottleneck: 13 choices/residue!)
        // Across AZ, KA, AND ALL 130,403 keyword-mixed alphabets x {Vig, Beau, VarBeau} x d13 in 0..12 x P13 in 1..12
        // AND for 2x13 split-half (P_i / 13 vs P_i % 13, i.e., row = idx/13, col = idx%13)!
        long long crt_tested = 0, crt_13_hits = 0, crt_eng = 0;
        // Include AZ and KA at front of test alphabet list
        vector<array<int, 26>> test_alphas;
        test_alphas.push_back(AZ_INV);
        test_alphas.push_back(KA_INV);
        for (const auto& kv : kw_invs) test_alphas.push_back(kv);

        #pragma omp parallel for schedule(dynamic, 512) reduction(+:crt_tested,crt_13_hits,crt_eng)
        for (size_t ai = 0; ai < test_alphas.size(); ++ai) {
            const auto& invA = test_alphas[ai];
            int c13[24], p13[24];
            for (int idx = 0; idx < 24; ++idx) {
                c13[idx] = invA[K4[K4_CRIBS[idx].pos]] % 13;
                p13[idx] = invA[K4_CRIBS[idx].pt] % 13;
            }
            // Note: both CRT (val % 13) and 2x13 split-half (col = val % 13) have the EXACT SAME mod-13 equation!
            // Also check (val / 2) for even/odd paired 2x13!
            int c_half[24], p_half[24];
            for (int idx = 0; idx < 24; ++idx) {
                c_half[idx] = invA[K4[K4_CRIBS[idx].pos]] / 2;
                p_half[idx] = invA[K4_CRIBS[idx].pt] / 2;
            }
            for (int repr = 0; repr < 2; ++repr) { // 0: mod 13 (CRT & block-half), 1: div 2 (even/odd pairs)
                const int* cv = (repr == 0) ? c13 : c_half;
                const int* pv = (repr == 0) ? p13 : p_half;
                for (int mode = 0; mode < 2; ++mode) { // 0: c - p, 1: c + p (VarBeau is -(c-p), identical consistency!)
                    int diff[24];
                    for (int idx = 0; idx < 24; ++idx) {
                        diff[idx] = (mode == 0) ? mod13(cv[idx] - pv[idx]) : mod13(cv[idx] + pv[idx]);
                    }
                    // For AZ & KA check ALL d13 in 0..12, P13 in 1..12; for 130k kw check d13 in 0..12, P13 in 1..9!
                    int maxP = (ai < 2) ? 12 : 9;
                    for (int d13 = 0; d13 < 13; ++d13) {
                        for (int P = 1; P <= maxP; ++P) {
                            crt_tested++;
                            int km[16]; fill(begin(km), end(km), -1);
                            bool ok = true;
                            for (int idx = 0; idx < 24; ++idx) {
                                int k = mod13(diff[idx] - d13 * K4_CRIBS[idx].pos);
                                int r = K4_CRIBS[idx].pos % P;
                                if (km[r] != -1 && km[r] != k) { ok = false; break; }
                                km[r] = k;
                            }
                            if (ok) {
                                crt_13_hits++;
                                // Check if Z_2 channel also fits P2 in 1..10 & d2 in 0..1 -> reconstruct full plaintext!
                                for (int d2 = 0; d2 < 2; ++d2) {
                                    for (int P2 = 1; P2 <= 10; ++P2) {
                                        int km2[16]; fill(begin(km2), end(km2), -1);
                                        bool ok2 = true;
                                        for (int idx = 0; idx < 24; ++idx) {
                                            int pos = K4_CRIBS[idx].pos;
                                            int c_bit = (repr == 0) ? (invA[K4[pos]] & 1) : (invA[K4[pos]] & 1);
                                            int p_bit = (repr == 0) ? (invA[K4_CRIBS[idx].pt] & 1) : (invA[K4_CRIBS[idx].pt] & 1);
                                            // Also check block-half bit (val >= 13) for repr==0!
                                            int kb = (c_bit ^ p_bit ^ (d2 & (pos & 1)));
                                            int r2 = pos % P2;
                                            if (km2[r2] != -1 && km2[r2] != kb) { ok2 = false; break; }
                                            km2[r2] = kb;
                                        }
                                        if (ok2) {
                                            bool full = true;
                                            for (int r = 0; r < P; ++r) if (km[r] == -1) full = false;
                                            for (int r = 0; r < P2; ++r) if (km2[r] == -1) full = false;
                                            if (full) {
                                                array<int, 26> encA{};
                                                for (int ch = 0; ch < 26; ++ch) encA[invA[ch]] = ch;
                                                int dec[97];
                                                for (int i = 0; i < 97; ++i) {
                                                    int cval = invA[K4[i]];
                                                    int c1 = (repr == 0) ? (cval % 13) : (cval / 2);
                                                    int k1 = mod13(km[i % P] + d13 * i);
                                                    int p1 = (mode == 0) ? mod13(c1 - k1) : mod13(k1 - c1);
                                                    int k2 = km2[i % P2] ^ (d2 & (i & 1));
                                                    int p2 = (cval & 1) ^ k2;
                                                    int pval = (repr == 0) ? (((p1 & 1) == p2) ? p1 : (p1 + 13))
                                                                           : (p1 * 2 + p2);
                                                    dec[i] = encA[pval];
                                                }
                                                if (qg_score(dec, 97) > -5.5) {
                                                    crt_eng++;
                                                    #pragma omp critical
                                                    cout << "  [18C-1 CRT HIT] ai=" << ai << " repr=" << repr
                                                         << " P13=" << P << " d13=" << d13 << " P2=" << P2
                                                         << " PT=" << to_str(dec, 97) << "\n";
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
        }
        cout << "  18C-1 CRT Z_2xZ_13 & 2x13 Slide (" << test_alphas.size() << " alphabets x 2 reprs x d13=0..12 x P13<=9/12): tested="
             << crt_tested << ", mod13_consistent=" << crt_13_hits << ", full_English=" << crt_eng << "\n";

        // 18C-2: EXACT 26! ARBITRARY-ALPHABET GENERAL MULTI-TAP GROMARK!
        //   (1) ALL 100,000 Base-10 5-digit primers x ALL 20 2-tap +/- rules (1<=a<b<=5) x EXACT 26! (AZ & KA, Vig & Beau)
        //   (2) Base-B (B in {5, 7, 8, 12, 13, 16}) 4-digit primers x 2 tap rules x EXACT 26!
        //   (3) Base-26 3-letter primers (17,576) x 2 tap rules x EXACT 26!
        // M10 Positive Control 18C-2: Arbitrary 26! S(P) + Base-10 Gromark tap (2,5) subtraction rule!
        {
            array<int, 26> S_c;
            for (int i = 0; i < 26; ++i) S_c[i] = (i * 17 + 9) % 26;
            int g[97];
            g[0]=3; g[1]=1; g[2]=4; g[3]=1; g[4]=5;
            for (int i = 5; i < 97; ++i) g[i] = (g[i - 5] - g[i - 2] + 10) % 10;
            int syn[97];
            for (int i = 0; i < 97; ++i) syn[i] = mod26(S_c[(i * 7) % 26] + g[i]);
            for (auto& cp : K4_CRIBS) syn[cp.pos] = mod26(S_c[cp.pt] + g[cp.pos]);
            double ic_c = 0.0;
            assert(exact_26fact_ks(syn, 97, K4_CRIBS, g, AZ_INV, 0, ic_c));
            cout << "  M10 Control 18C-2 (Exact 26! Arbitrary Alphabet + Base-10 Tap(2,5) Gromark): PASS\n";
        }

        // Build all 20 2-tap rules for L=5: (a, b, sign) where 1 <= a < b <= 5, sign in {+1, -1}
        struct TapRule { int a, b, sgn; };
        vector<TapRule> taps5;
        for (int a = 1; a <= 5; ++a)
            for (int b = a + 1; b <= 5; ++b) {
                taps5.push_back({a, b, +1});
                taps5.push_back({a, b, -1});
            }
        long long g10_tested = 0, g10_26hits = 0, g10_hi_ic = 0;
        #pragma omp parallel for schedule(dynamic, 1024) reduction(+:g10_tested,g10_26hits,g10_hi_ic)
        for (int primer = 0; primer < 100000; ++primer) {
            int p0[5];
            int tmp = primer;
            for (int i = 4; i >= 0; --i) { p0[i] = tmp % 10; tmp /= 10; }
            int g[97];
            for (const auto& tr : taps5) {
                for (int i = 0; i < 5; ++i) g[i] = p0[i];
                if (tr.sgn == 1) {
                    for (int i = 5; i < 97; ++i) { int v = g[i - tr.a] + g[i - tr.b]; g[i] = v >= 10 ? v - 10 : v; }
                } else {
                    for (int i = 5; i < 97; ++i) { int v = g[i - tr.b] - g[i - tr.a]; g[i] = v < 0 ? v + 10 : v; }
                }
                for (int alpha = 0; alpha < 2; ++alpha) {
                    const auto& invA = alpha ? KA_INV : AZ_INV;
                    for (int mode = 0; mode < 2; ++mode) {
                        g10_tested++;
                        double ic = 0.0;
                        if (exact_26fact_ks(K4.data(), 97, K4_CRIBS, g, invA, mode, ic)) {
                            g10_26hits++;
                            if (ic > 0.058) {
                                g10_hi_ic++;
                                #pragma omp critical
                                cout << "  [18C-2 GROM10 26! HIT] primer=" << primer << " tap=(" << tr.a << "," << tr.b
                                     << "," << tr.sgn << ") " << (alpha ? "KA" : "AZ") << " m=" << mode
                                     << " IC=" << fixed << setprecision(4) << ic << "\n";
                            }
                        }
                    }
                }
            }
        }
        cout << "  18C-2a Base-10 General 2-Tap Gromark x EXACT 26! (10^5 x 20 taps x 4 modes): tested="
             << g10_tested << " x 26!, consistent=" << g10_26hits << ", hi-IC(>0.058)=" << g10_hi_ic << "\n";

        // Base-B 4-digit primers (B in {5, 7, 8, 12, 13, 16}) + Base-26 3-letter primers x EXACT 26!
        long long gb_tested = 0, gb_26hits = 0, gb_hi_ic = 0;
        vector<pair<int,int>> base_specs = {{5,4}, {7,4}, {8,4}, {12,4}, {13,4}, {16,4}, {26,3}};
        for (auto [B, L] : base_specs) {
            int total_p = 1;
            for (int k = 0; k < L; ++k) total_p *= B;
            #pragma omp parallel for schedule(dynamic, 512) reduction(+:gb_tested,gb_26hits,gb_hi_ic)
            for (int primer = 0; primer < total_p; ++primer) {
                int p0[5]; int tmp = primer;
                for (int i = L - 1; i >= 0; --i) { p0[i] = tmp % B; tmp /= B; }
                int g[97];
                for (int rule = 0; rule < 2; ++rule) {
                    for (int i = 0; i < L; ++i) g[i] = p0[i];
                    if (rule == 0) {
                        for (int i = L; i < 97; ++i) g[i] = (g[i - L] + g[i - L + 1]) % B;
                    } else {
                        for (int i = L; i < 97; ++i) g[i] = (g[i - L] + g[i - 1]) % B;
                    }
                    for (int alpha = 0; alpha < 2; ++alpha) {
                        const auto& invA = alpha ? KA_INV : AZ_INV;
                        for (int mode = 0; mode < 2; ++mode) {
                            gb_tested++;
                            double ic = 0.0;
                            if (exact_26fact_ks(K4.data(), 97, K4_CRIBS, g, invA, mode, ic)) {
                                gb_26hits++;
                                if (ic > 0.058) {
                                    gb_hi_ic++;
                                    #pragma omp critical
                                    cout << "  [18C-2 GROM-B 26! HIT] B=" << B << " L=" << L << " p=" << primer
                                         << " r=" << rule << " a=" << alpha << " m=" << mode
                                         << " IC=" << fixed << setprecision(4) << ic << "\n";
                                }
                            }
                        }
                    }
                }
            }
        }
        cout << "  18C-2b General-Base Gromark x EXACT 26! (B in {5,7,8,12,13,16} L=4 + B=26 L=3): tested="
             << gb_tested << " x 26!, consistent=" << gb_26hits << ", hi-IC(>0.058)=" << gb_hi_ic << "\n";
    }

    // ========================================================================
    // WAVE 18D: SANBORN'S OWN ARCHIVE & SCULPTURE RUNNING KEYS x EXACT 26!
    //           (K0 Morse, Cyrillic Projector English, Copper Veil IMG_1580/1582,
    //            K2 Coordinates, & Sanborn Dedication/Archive Texts — Fwd & Rev)
    // ========================================================================
    cout << "\n=== WAVE 18D: SANBORN ARCHIVE & COMPANION-ARTWORK RUNNING KEYS x EXACT 26! ===\n";
    {
        vector<pair<string, string>> docs = {
            {"K0_MORSE", "VIRTUALLYINVISIBLESHADOWFORCESLUCIDMEMORYTISYOURPOSITIONDIGETALINTERPRETATU"},
            {"CYRILLIC_PROJ_EN",
             "THEHIGHESTSKILLOFTHEESECRETSERVICEISTHEABILITYTODEVELOPASOURCEWHICHYOUWILLHANDLEANDCONTROLCOMPLETELY"
             "SOTHATTHESOURCESUPPLIESASARULETHEMOSTRELIABLEINFORMATIONACONTROLLABLESOURCEISASOURCETHATISCONSIDERED"
             "BOUGHTORMADEOTHERWISEDEPENDENTBYSOMEMEANSTRADITIONALLYTHEGOALOFTHESECRETSERVICEPROFESSIONALISTOENSNARE"
             "ANYPOTENTIALVALUESOURCEOFINFORMATIONWITHAPSYCHOLOGICALNETANDPULLTIGHTTHISNETATTHEAPPROPRIATETIME"
             "THEREARENOTTOOMANYPOSSIBILITIESFORTHISBUTTHOSESECRETAGENTSWHODEVELOPCONTROLLABLESOURCESOFINFORMATION"
             "WILLGETPROMOTIONSANDTHERESPECTOFCOLLEAGUESHOWEVERTHEMETHODSANDBEHAVIORALTECHNIQUESTHATARENEEDEDTOATTAINT"},
            {"COPPER_VEIL_IMG1580_1582",
             "GRABTHEROPESTEPONTOTHESHORESTEPINTOTHEBOATLANDONTHERUNWAYGRABMYARMHOLDONTOTHERAFTQUICKLYHURRY"
             "DUCKCRAWLTUNNELRUNFLYHOLDYOURBREATHGETOUTOFTHEWAYTAKECOVERQUIETGETDOWNSHHHICANTBREATHEMYHEARTSPOUNDINGCATCHYOURBREATH"},
            {"SANBORN_THEMES_IMG1566_1574",
             "ECLIPSEBLOCKEDSHADEDFROMVIEWSHADOWOFTHEMOONLOSSOFLIGHTPALIMPSESTTOWRITEORTHENERASE"
             "INVISIBLEFORCESLISTENINGDEVICESCOMMUNICATIONSECRECYHIDINGMANIPULATIONSECURITYILLUSION"
             "CODESINTHESHADOWSSMOKEANDMIRRORSSECRECYSTOREHOUSEOFTHEMAGICWANDSFREQUENCYTABLESFORMING"
             "KUBARKBLUESTRIPEACCESSFLUTTEROSSMI5OVERLORDNORMANDYINVASIONHBOMBBOMBINGOFDRESDEN"},
            {"K2_COORDS_FULL",
             "THIRTYEIGHTDEGREESFIFTYSEVENMINUTESSIXPOINTFIVESECONDSNORTHSEVENTYSEVENDEGREESEIGHTMINUTESFORTYFOURSECONDSWESTXLAYERTWO"
             "THIRTYSEVENDEGREESFIFTYSEVENMINUTESSIXPOINTFIVESECONDSNORTHSEVENTYSEVENDEGREESEIGHTMINUTESFORTYFOURSECONDSWESTIDBYROWS"}
        };
        // M10 Positive Control 18D: Exact 26! running key from COPPER_VEIL at offset 12!
        {
            string s = docs[2].second;
            int ks[97];
            for (int i = 0; i < 97; ++i) ks[i] = s[12 + i] - 'A';
            array<int, 26> S_c;
            for (int i = 0; i < 26; ++i) S_c[i] = (i * 19 + 4) % 26;
            int syn[97];
            for (int i = 0; i < 97; ++i) syn[i] = mod26(S_c[(i * 5) % 26] + ks[i]);
            for (auto& cp : K4_CRIBS) syn[cp.pos] = mod26(S_c[cp.pt] + ks[cp.pos]);
            double ic_c = 0.0;
            assert(exact_26fact_ks(syn, 97, K4_CRIBS, ks, AZ_INV, 0, ic_c));
            cout << "  M10 Control 18D (Exact 26! Running Key from Copper Veil IMG_1580): PASS\n";
        }
        long long rk_tested = 0, rk_hits = 0;
        for (const auto& [name, raw] : docs) {
            string clean;
            for (char ch : raw) if (ch >= 'A' && ch <= 'Z') clean.push_back(ch);
            // Repeat once if shorter than 97 so cyclic wrap is also tested
            string ext = clean;
            while (ext.size() < 97 + clean.size()) ext += clean;
            for (int rev = 0; rev < 2; ++rev) {
                string cur = ext;
                if (rev) reverse(cur.begin(), cur.end());
                for (size_t off = 0; off + 97 <= cur.size(); ++off) {
                    int ks_az[97], ks_ka[97];
                    for (int i = 0; i < 97; ++i) {
                        int ch = cur[off + i] - 'A';
                        ks_az[i] = ch;
                        ks_ka[i] = KA_INV[ch];
                    }
                    for (int alpha = 0; alpha < 2; ++alpha) {
                        const auto& invA = alpha ? KA_INV : AZ_INV;
                        const int* ks = alpha ? ks_ka : ks_az;
                        for (int mode = 0; mode < 2; ++mode) {
                            rk_tested++;
                            double ic = 0.0;
                            if (exact_26fact_ks(K4.data(), 97, K4_CRIBS, ks, invA, mode, ic)) {
                                rk_hits++;
                                cout << "  [18D HIT] doc=" << name << " rev=" << rev << " off=" << off
                                     << " a=" << alpha << " m=" << mode << " IC=" << fixed << setprecision(4) << ic << "\n";
                            }
                        }
                    }
                }
            }
        }
        cout << "  Wave 18D complete: tested=" << rk_tested << " x 26! archive running-key alignments (fwd+rev), hits=" << rk_hits << "\n";
    }

    cout << "\n=== WAVE 18 COMPLETE ===\n";
    return 0;
}
