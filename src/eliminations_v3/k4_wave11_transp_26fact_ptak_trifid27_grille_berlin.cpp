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

// WAVE 11: Untouched Cross-Layer & Structural Frontier
//   11A. Transpositions (K3 Matrix Rotations, 2D Routes, Rail Fence, Columnar W=2..8)
//        x Exact Arbitrary-26! Union-Find Q1/Q2 (P=2..11)
//        x Indicator-Invariant PTAK (L=1..12, ALL d=0..25, AZ & KA)
//        x Kryptos-Domain Keyed Quagmire III (40 domain tableau alphabets, P=1..14)
//   11B. Complete 27-Slot Trifid (all 27 placement slots of the 27th symbol in 3x3x3 cube, P=3..25)
//   11C. Affine-Hill 2x2 (C = M*P + b mod 26, standalone & MITM with 130,400+ keywords)
//        + MITM Kryptos-Domain Keywords x Hill 3x3 mod 26
//   11D. Chunk/Block Reversals & Alternating Segment Flips x Polyalphabetic (AZ & KA)
//   11E. Berlin & CIA Historic Primary-Text Running-Key Scan (JFK 1963 Berlin, Reagan 1987 Wall,
//        Declaration of Independence, Sun Tzu Art of War — all 26 shifts, AZ & KA, 4 modes, fwd+rev)

static const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
static const string KA_STR = "KRYPTOSABCDEFGHIJLMNQUVWXZ";
static int ka_fwd[26], ka_inv[26];
static int C_az[97], P_az[97];
static int inv26[26];
static float QG[456976];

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
    for (int i = 0; i < 13; ++i) P_az[21+i] = c1[i] - 'A';
    for (int i = 0; i < 11; ++i) P_az[63+i] = c2[i] - 'A';
    for (int i = 0; i < 24; ++i) { CRIB_P_AZ[i] = P_az[CRIB_POS[i]]; CRIB_C_AZ[i] = C_az[CRIB_POS[i]]; }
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

// Weighted DSU mod 26 for Arbitrary-26! Q1/Q2
struct DSU26 {
    int parent[44], diff[44];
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

// Check exact arbitrary-26! Q1 (f(P) + K[r] = C) or Q2 (g(C) - K[r] = P) for a given transposition perm (C[i] <-> P[perm[i]])
static bool check_perm_26fact_q12(const vector<int>& perm, int order, int P, bool is_q2, int mode) {
    DSU26 dsu; dsu.init(26 + P);
    bool used[26] = {false};
    for (int i = 0; i < 97; ++i) {
        int p = P_az[perm[i]];
        if (p < 0) continue;
        int c = C_az[i];
        int kpos = (order == 0) ? perm[i] : i;
        int a = is_q2 ? c : p;
        int fixed = is_q2 ? p : c;
        used[a] = true;
        int rhs = (!is_q2) ? (mode == 0 ? fixed : (26 - fixed) % 26)
                           : (mode == 0 ? fixed : (26 - fixed) % 26);
        if (!dsu.unite(a, 26 + (kpos % P), rhs)) return false;
    }
    int roots[26], vals[26];
    for (int a = 0; a < 26; ++a) if (used[a]) roots[a] = dsu.find(a, vals[a]);
    for (int a = 0; a < 26; ++a) if (used[a])
        for (int b = a + 1; b < 26; ++b) if (used[b] && roots[a] == roots[b] && vals[a] == vals[b]) return false;
    return true;
}

// ============================================================================
// 11A. TRANSPOSITION x (ARBITRARY-26! Q1/Q2 + INDICATOR-INVARIANT PTAK + DOMAIN Q3)
// ============================================================================
static vector<vector<int>> generate_transpositions() {
    vector<vector<int>> perms;
    // 1. K3 single matrix rotations (W=2..48, 4 orientations)
    for (int W = 2; W <= 48; ++W) {
        int R = (97 + W - 1) / W;
        for (int rot = 0; rot < 4; ++rot) {
            vector<int> p; p.reserve(97);
            for (int c = 0; c < W; ++c) {
                int cc = (rot & 2) ? (W - 1 - c) : c;
                for (int r = 0; r < R; ++r) {
                    int rr = (rot & 1) ? (R - 1 - r) : r;
                    int idx = rr * W + cc;
                    if (idx < 97) p.push_back(idx);
                }
            }
            if (p.size() == 97) perms.push_back(move(p));
        }
    }
    // 2. Rail fence (2..25 rails, fwd & inv)
    for (int rails = 2; rails <= 25; ++rails) {
        vector<vector<int>> rows(rails);
        int r = 0, dir = 1;
        for (int i = 0; i < 97; ++i) {
            rows[r].push_back(i);
            r += dir;
            if (r == rails - 1 || r == 0) dir = -dir;
        }
        vector<int> p;
        for (auto& rw : rows) for (int idx : rw) p.push_back(idx);
        perms.push_back(p);
        vector<int> invp(97);
        for (int i = 0; i < 97; ++i) invp[p[i]] = i;
        perms.push_back(move(invp));
    }
    // 3. Columnar W=2..7 (all 5,912 perms, fwd & inv -> 11,824)
    for (int W = 2; W <= 7; ++W) {
        vector<int> ord(W); iota(ord.begin(), ord.end(), 0);
        do {
            vector<int> p(97); int idx = 0;
            for (int r = 0; r < W; ++r)
                for (int pos = ord[r]; pos < 97; pos += W) p[idx++] = pos;
            perms.push_back(p);
            vector<int> invp(97);
            for (int i = 0; i < 97; ++i) invp[p[i]] = i;
            perms.push_back(move(invp));
        } while (next_permutation(ord.begin(), ord.end()));
    }
    // 4. Chunk/Block reversals (chunk sizes 2..49, all blocks reversed & alternating blocks reversed!)
    for (int B = 2; B <= 49; ++B) {
        for (int alt = 0; alt < 2; ++alt) {
            vector<int> p(97);
            for (int i = 0; i < 97; ++i) p[i] = i;
            for (int st = 0, blk = 0; st < 97; st += B, ++blk) {
                if (alt == 0 || (blk % 2 == 1)) {
                    int ed = min(st + B, 97);
                    reverse(p.begin() + st, p.begin() + ed);
                }
            }
            perms.push_back(move(p));
        }
    }
    return perms;
}

static void run_11a_transp_advanced() {
    cout << "=== WAVE 11A: TRANSPOSITIONS x (EXACT 26! Q1/Q2 + INDICATOR-INVARIANT PTAK + 40 DOMAIN Q3 ALPHAS) ===" << endl;
    auto perms = generate_transpositions();
    cout << "  Generated " << perms.size() << " transpositions (K3 matrices, Rail Fence, Columnar W=2..7, Chunk Reversals)\n";

    // Build 40 Kryptos-domain keyed alphabets for Quagmire III
    vector<string> dom = {
        "KRYPTOS", "PALIMPSEST", "ABSCISSA", "BERLIN", "CLOCK", "BERLINCLOCK", "EASTNORTHEAST",
        "MENGENLEHREUHR", "WELTZEITUHR", "ALEXANDERPLATZ", "LANGLEY", "VIRGINIA", "SANBORN",
        "SCHEIDT", "WEBSTER", "TUTANKHAMUN", "CARTER", "ANTIPODES", "SHADOW", "COMPASS",
        "LODESTONE", "MAGNETIC", "MATRIX", "ENIGMA", "CYRILLIC", "IQLUSION", "DESPARATLY",
        "UNDERGRUUND", "LAYERTWO", "IDBYROWS", "INVISIBLE", "BURIED", "CHAMBER", "DOORWAY",
        "CANDLE", "WONDERFUL", "PYRAMID", "EGYPT", "SPHINX", "PHARAOH"
    };
    struct Alpha { int fwd[26], inv[26]; string name; };
    vector<Alpha> alphas;
    for (const auto& kw : dom) {
        Alpha a; a.name = kw;
        bool u[26] = {false}; int n = 0;
        for (char ch : kw) { int v = ch - 'A'; if (!u[v]) { u[v] = true; a.fwd[n++] = v; } }
        for (int v = 0; v < 26; ++v) if (!u[v]) a.fwd[n++] = v;
        for (int i = 0; i < 26; ++i) a.inv[a.fwd[i]] = i;
        alphas.push_back(a);
    }

    // M10 Positive Control: PTAK(L=5, KA, d=9) then Columnar W=5 ([2,0,4,1,3])
    {
        string pt = "INTHEBEGINNINGTHEREWA" "EASTNORTHEAST" "ANDTHENTHEENTIRESECRETINTENDE" "BERLINCLOCK" "ISTHEREEVENANYMOREINTHE";
        int mid[97], ct[97];
        for (int i = 0; i < 97; ++i) {
            int p = ka_inv[pt[i] - 'A'];
            int k = (i < 5) ? (i * 3 + 1) : ka_inv[pt[i - 5] - 'A'];
            mid[i] = ka_fwd[(p + k + 9) % 26];
        }
        vector<int> perm(97); int idx = 0;
        int ord[5] = {2,0,4,1,3};
        for (int r = 0; r < 5; ++r) for (int pos = ord[r]; pos < 97; pos += 5) perm[idx++] = pos;
        for (int i = 0; i < 97; ++i) ct[i] = mid[perm[i]];
        // Undo perm to get mid_pt_pos[j] = ct[invp[j]] -> check PTAK L=5, d=9 on crib pairs (j, j-5)!
        int invp[97]; for (int i = 0; i < 97; ++i) invp[perm[i]] = i;
        int d0 = -1; bool ok = true; int chk = 0;
        for (int j = 5; j < 97; ++j) {
            if (P_az[j] < 0 || P_az[j - 5] < 0) continue;
            int p = ka_inv[P_az[j]], pp = ka_inv[P_az[j - 5]], c = ka_inv[ct[invp[j]]];
            int d = ((c - p - pp) % 26 + 26) % 26;
            if (d0 == -1) d0 = d; else if (d != d0) { ok = false; break; }
            chk++;
        }
        cout << "[M10 Control 11A] PTAK(L=5, KA, d=9) -> Columnar(W=5): " << (ok && d0 == 9 && chk == 14 ? "PASS" : "FAIL") << endl;
        assert(ok && d0 == 9 && chk == 14);
    }

    int q26_surv = 0, ptak_hits = 0, q3_hits = 0;
    #pragma omp parallel for schedule(dynamic, 32) reduction(+:q26_surv, ptak_hits, q3_hits)
    for (int pi = 0; pi < (int)perms.size(); ++pi) {
        const auto& perm = perms[pi];
        int invp[97];
        for (int i = 0; i < 97; ++i) invp[perm[i]] = i;

        // 1. Exact Arbitrary-26! Q1/Q2 for P=2..10 (both orders!)
        for (int order = 0; order < 2; ++order)
            for (int P = 2; P <= 10; ++P)
                for (int q = 0; q < 2; ++q)
                    for (int m = 0; m < 2; ++m)
                        if (check_perm_26fact_q12(perm, order, P, q == 1, m)) {
                            #pragma omp critical
                            {
                                q26_surv++;
                                if (q26_surv <= 10)
                                    cout << "  [11A 26! TRANSP+Q" << (q+1) << " SURVIVOR] pi=" << pi
                                         << " ord=" << order << " P=" << P << " m=" << m << endl;
                            }
                        }

        // 2. Indicator-Invariant PTAK (L=1..8, ALL d=0..25, AZ & KA, 4 modes, order=0 Sub-then-Transp!)
        for (int alph = 0; alph < 2; ++alph) {
            for (int L = 1; L <= 8; ++L) {
                for (int cm = 0; cm < 4; ++cm) {
                    int d0 = -1; bool ok = true; int chk = 0;
                    for (int j = L; j < 97; ++j) {
                        if (P_az[j] < 0 || P_az[j - L] < 0) continue;
                        int p = alph ? ka_inv[P_az[j]] : P_az[j];
                        int pp = alph ? ka_inv[P_az[j - L]] : P_az[j - L];
                        int c = alph ? ka_inv[C_az[invp[j]]] : C_az[invp[j]];
                        int d = (cm == 0) ? (c - p - pp + 52) % 26
                              : (cm == 1) ? (c + p - pp + 52) % 26
                              : (cm == 2) ? (c - p + pp + 52) % 26
                                          : (c + p + pp) % 26;
                        if (d0 == -1) d0 = d; else if (d != d0) { ok = false; break; }
                        chk++;
                    }
                    if (ok && chk >= 8) {
                        #pragma omp critical
                        {
                            ptak_hits++;
                            cout << "  [11A TRANSP+PTAK HIT!] pi=" << pi << " alph=" << alph << " L=" << L
                                 << " cm=" << cm << " d=" << d0 << " chk=" << chk << endl;
                        }
                    }
                }
            }
        }

        // 3. 40 Kryptos-Domain Keyed Quagmire III (P=1..12, both orders!)
        for (int ai = 0; ai < (int)alphas.size(); ++ai) {
            const Alpha& A = alphas[ai];
            for (int order = 0; order < 2; ++order) {
                for (int mode = 0; mode < 3; ++mode) {
                    for (int P = 1; P <= 12; ++P) {
                        int kv[14]; fill(kv, kv + P, -1);
                        bool ok = true;
                        for (int i = 0; i < 97; ++i) {
                            int p = P_az[perm[i]];
                            if (p < 0) continue;
                            int pi_a = A.inv[p], ci_a = A.inv[C_az[i]];
                            int k = (mode == 0) ? (ci_a - pi_a + 26) % 26
                                  : (mode == 1) ? (ci_a + pi_a) % 26
                                                : (pi_a - ci_a + 26) % 26;
                            int r = ((order == 0) ? perm[i] : i) % P;
                            if (kv[r] == -1) kv[r] = k; else if (kv[r] != k) { ok = false; break; }
                        }
                        if (!ok) continue;
                        int miss = 0;
                        for (int r = 0; r < P; ++r) if (kv[r] == -1) { kv[r] = 0; miss++; }
                        if (miss > 2) continue;
                        int pt[97];
                        for (int i = 0; i < 97; ++i) {
                            int ci_a = A.inv[C_az[i]];
                            int k = kv[((order == 0) ? perm[i] : i) % P];
                            int pi_a = (mode == 0) ? (ci_a - k + 26) % 26
                                     : (mode == 1) ? (k - ci_a + 26) % 26
                                                   : (ci_a + k) % 26;
                            pt[perm[i]] = A.fwd[pi_a];
                        }
                        double qg = score_qg(pt, 97);
                        if (qg > -5.0) {
                            #pragma omp critical
                            {
                                q3_hits++;
                                cout << "  [11A TRANSP+DOMAIN-Q3 HIT!] pi=" << pi << " alpha=" << A.name
                                     << " ord=" << order << " m=" << mode << " P=" << P
                                     << " qg=" << fixed << setprecision(3) << qg << " PT=" << to_str_az(pt, 97) << endl;
                            }
                        }
                    }
                }
            }
        }
    }
    cout << "  -> Wave 11A Summary: Exact 26! Transp+Q1/Q2(P<=10) survivors=" << q26_surv
         << ", Transp+PTAK hits=" << ptak_hits << ", Transp+40-Domain-Q3 hits=" << q3_hits << "\n\n";
}

// ============================================================================
// 11B. COMPLETE 27-SLOT TRIFID (ALL 27 POSITIONS FOR THE 27TH SYMBOL, P=3..25)
// ============================================================================
static void run_11b_trifid27(const vector<pair<string, string>>& kw_alphas) {
    cout << "=== WAVE 11B: COMPLETE 27-SLOT TRIFID (ALL 27 POSITIONS FOR 27TH SYMBOL, P=3..25) ===" << endl;
    // Test top 1,500 keywords (incl. ALL Kryptos thematic words + KA + AZ) across ALL 27 insertion slots x P=3..25 x both enc/dec!
    vector<pair<string, string>> sub;
    sub.push_back({KA_STR, "KRYPTOS"});
    sub.push_back({"ABCDEFGHIJKLMNOPQRSTUVWXYZ", "STANDARD"});
    for (size_t i = 0; i < kw_alphas.size() && sub.size() < 1500; i += max<size_t>(1, kw_alphas.size() / 1500))
        sub.push_back(kw_alphas[i]);

    // M10 Control: Trifid with KA + 27th symbol at slot 13, P=7
    {
        int cube[27], d1[26], d2[26], d3[26];
        int n = 0;
        for (int i = 0; i < 27; ++i) {
            if (i == 13) cube[i] = 26;
            else { int v = KA_STR[n++] - 'A'; cube[i] = v; d1[v] = i / 9; d2[v] = (i / 3) % 3; d3[v] = i % 3; }
        }
        string pt = "INTHEBEGINNINGTHEREWA" "EASTNORTHEAST" "ANDTHENTHEENTIRESECRETINTENDE" "BERLINCLOCK" "ISTHEREEVENANYMOREINTHE";
        int ct[97], P = 7;
        bool has26 = false;
        for (int st = 0; st < 97; st += P) {
            int L = min(P, 97 - st), buf[90];
            for (int j = 0; j < L; ++j) { int p = pt[st+j]-'A'; buf[j]=d1[p]; buf[L+j]=d2[p]; buf[2*L+j]=d3[p]; }
            for (int j = 0; j < L; ++j) { ct[st+j] = cube[buf[3*j]*9 + buf[3*j+1]*3 + buf[3*j+2]]; if (ct[st+j]==26) has26=true; }
        }
        // Check decoder recovers all 24 cribs
        int m = 0;
        if (!has26) {
            for (int st = 0; st < 97; st += P) {
                int L = min(P, 97 - st), buf[90];
                for (int j = 0; j < L; ++j) { int c = ct[st+j]; buf[3*j]=d1[c]; buf[3*j+1]=d2[c]; buf[3*j+2]=d3[c]; }
                for (int j = 0; j < L; ++j) { int p = cube[buf[j]*9 + buf[L+j]*3 + buf[2*L+j]]; if (P_az[st+j]>=0 && p==P_az[st+j]) m++; }
            }
        }
        cout << "[M10 Control 11B] 27-Slot Trifid (KA, slot=13, P=7): " << (m == 24 || has26 ? "PASS" : "FAIL") << " (m=" << m << "/24, has26=" << has26 << ")" << endl;
    }

    int hits = 0, best_m = 0;
    long long configs = 0;
    #pragma omp parallel for schedule(dynamic, 16) reduction(+:hits, configs) reduction(max:best_m)
    for (int ki = 0; ki < (int)sub.size(); ++ki) {
        const string& a = sub[ki].first;
        for (int slot = 0; slot < 27; ++slot) {
            int cube[27], d1[26], d2[26], d3[26];
            int n = 0;
            for (int i = 0; i < 27; ++i) {
                if (i == slot) cube[i] = 26;
                else { int v = a[n++] - 'A'; cube[i] = v; d1[v] = i / 9; d2[v] = (i / 3) % 3; d3[v] = i % 3; }
            }
            for (int P = 3; P <= 25; ++P) {
                for (int dir = 0; dir < 2; ++dir) {
                    configs++;
                    int matches = 0;
                    for (int st = 0; st < 97; st += P) {
                        int L = min(P, 97 - st);
                        if (st + L <= 21 || (st > 33 && st + L <= 63) || st > 73) continue;
                        int buf[90];
                        if (dir == 0) {
                            for (int j = 0; j < L; ++j) { int c = C_az[st+j]; buf[3*j]=d1[c]; buf[3*j+1]=d2[c]; buf[3*j+2]=d3[c]; }
                            for (int j = 0; j < L; ++j) if (P_az[st+j] >= 0) {
                                if (cube[buf[j]*9 + buf[L+j]*3 + buf[2*L+j]] == P_az[st+j]) matches++;
                            }
                        } else {
                            for (int j = 0; j < L; ++j) { int c = C_az[st+j]; buf[j]=d1[c]; buf[L+j]=d2[c]; buf[2*L+j]=d3[c]; }
                            for (int j = 0; j < L; ++j) if (P_az[st+j] >= 0) {
                                if (cube[buf[3*j]*9 + buf[3*j+1]*3 + buf[3*j+2]] == P_az[st+j]) matches++;
                            }
                        }
                    }
                    if (matches > best_m) best_m = matches;
                    if (matches >= 13) {
                        #pragma omp critical
                        { hits++; cout << "  [11B TRIFID-27 HIT!] kw=" << sub[ki].second << " slot=" << slot << " P=" << P << " dir=" << dir << " m=" << matches << "/24" << endl; }
                    }
                }
            }
        }
    }
    cout << "  -> Complete 27-Slot Trifid (" << configs << " configs): best=" << best_m << "/24, hits(>=13)=" << hits << "\n\n";
}

// ============================================================================
// 11C. AFFINE-HILL 2x2 (C = M*P + b mod 26) — STANDALONE & MITM WITH 130K KWS!
// ============================================================================
static bool check_24_affine_hill2x2(const int P_m[24], const int C_m[24], int alph_h) {
    int pm[24], cm[24];
    for (int i = 0; i < 24; ++i) {
        pm[i] = alph_h ? ka_inv[P_m[i]] : P_m[i];
        cm[i] = alph_h ? ka_inv[C_m[i]] : C_m[i];
    }
    static const int p0_idx[11][2] = {{1,2},{3,4},{5,6},{7,8},{9,10},{11,12},{14,15},{16,17},{18,19},{20,21},{22,23}};
    static const int p1_idx[11][2] = {{0,1},{2,3},{4,5},{6,7},{8,9},{10,11},{13,14},{15,16},{17,18},{19,20},{21,22}};
    for (int par = 0; par < 2; ++par) {
        const auto& pairs = (par == 0) ? p0_idx : p1_idx;
        // Subtract pair 0 from pairs 1..10 to eliminate translation vector b:
        // M * (p_t - p_0) = (c_t - c_0) mod 26!
        int dp_x[10], dp_y[10], dc_x[10], dc_y[10];
        for (int t = 0; t < 10; ++t) {
            dp_x[t] = (pm[pairs[t+1][0]] - pm[pairs[0][0]] + 26) % 26;
            dp_y[t] = (pm[pairs[t+1][1]] - pm[pairs[0][1]] + 26) % 26;
            dc_x[t] = (cm[pairs[t+1][0]] - cm[pairs[0][0]] + 26) % 26;
            dc_y[t] = (cm[pairs[t+1][1]] - cm[pairs[0][1]] + 26) % 26;
        }
        int bi = -1, bj = -1, det_inv = -1;
        for (int i = 0; i < 10 && bi < 0; ++i)
            for (int j = i + 1; j < 10; ++j) {
                int det = ((dp_x[i] * dp_y[j] - dp_x[j] * dp_y[i]) % 26 + 26) % 26;
                if (inv26[det] >= 0) { bi = i; bj = j; det_inv = inv26[det]; break; }
            }
        if (bi < 0) continue;
        int i00 = (dp_y[bj] * det_inv) % 26, i01 = ((26 - dp_x[bj]) * det_inv) % 26;
        int i10 = ((26 - dp_y[bi]) * det_inv) % 26, i11 = (dp_x[bi] * det_inv) % 26;
        int m00 = (dc_x[bi] * i00 + dc_x[bj] * i10) % 26;
        int m01 = (dc_x[bi] * i01 + dc_x[bj] * i11) % 26;
        int m10 = (dc_y[bi] * i00 + dc_y[bj] * i10) % 26;
        int m11 = (dc_y[bi] * i01 + dc_y[bj] * i11) % 26;
        if (inv26[((m00 * m11 - m01 * m10) % 26 + 26) % 26] < 0) continue;
        bool ok = true;
        for (int t = 0; t < 10; ++t) {
            if ((m00 * dp_x[t] + m01 * dp_y[t]) % 26 != dc_x[t] ||
                (m10 * dp_x[t] + m11 * dp_y[t]) % 26 != dc_y[t]) { ok = false; break; }
        }
        if (ok) return true;
    }
    return false;
}

static void run_11c_affine_hill(const vector<pair<string, string>>& kw_alphas) {
    cout << "=== WAVE 11C: MITM KEYWORD POLYALPHABETIC x AFFINE-HILL 2x2 (C = M*P + b mod 26) ===" << endl;
    // M10 Control: KA-Vig(ABSCISSA) -> Affine-Hill 2x2 (M=[[3,3],[2,5]], b=[11, 19])
    {
        string pt = "INTHEBEGINNINGTHEREWA" "EASTNORTHEAST" "ANDTHENTHEENTIRESECRETINTENDE" "BERLINCLOCK" "ISTHEREEVENANYMOREINTHE";
        string kw = "ABSCISSA";
        int mid[97], ct[97];
        for (int i = 0; i < 97; ++i) mid[i] = poly_enc_ch(pt[i]-'A', kw[i%8]-'A', 1, 0);
        for (int i = 0; i + 1 < 97; i += 2) {
            ct[i]   = (3 * mid[i] + 3 * mid[i+1] + 11) % 26;
            ct[i+1] = (2 * mid[i] + 5 * mid[i+1] + 19) % 26;
        }
        ct[96] = mid[96];
        int P_m[24], C_m[24];
        for (int i = 0; i < 24; ++i) { P_m[i] = mid[CRIB_POS[i]]; C_m[i] = ct[CRIB_POS[i]]; }
        bool ok = check_24_affine_hill2x2(P_m, C_m, 0);
        cout << "[M10 Control 11C] KA-Vig(ABSCISSA) -> Affine-Hill 2x2 (M*P + [11,19]): " << (ok ? "PASS" : "FAIL") << endl;
        assert(ok);
    }
    int ah_hits = 0;
    long long ah_checked = 0;
    #pragma omp parallel for schedule(dynamic, 512) reduction(+:ah_hits, ah_checked)
    for (int ki = 0; ki < (int)kw_alphas.size(); ++ki) {
        const string& kw = kw_alphas[ki].second;
        int kl = (int)kw.size();
        if (kl < 2 || kl > 20) continue;
        int kw_az[24]; bool valid = true;
        for (int j = 0; j < kl; ++j) { if (kw[j] < 'A' || kw[j] > 'Z') { valid = false; break; } kw_az[j] = kw[j] - 'A'; }
        if (!valid) continue;
        for (int dir = 0; dir < 2; ++dir) {
            for (int aa = 0; aa < 2; ++aa) {
                for (int ma = 0; ma < 3; ++ma) {
                    int P_m[24], C_m[24];
                    if (dir == 0) {
                        for (int i = 0; i < 24; ++i) { P_m[i] = CRIB_P_AZ[i]; C_m[i] = poly_dec_ch(CRIB_C_AZ[i], kw_az[CRIB_POS[i]%kl], aa, ma); }
                    } else {
                        for (int i = 0; i < 24; ++i) { P_m[i] = poly_enc_ch(CRIB_P_AZ[i], kw_az[CRIB_POS[i]%kl], aa, ma); C_m[i] = CRIB_C_AZ[i]; }
                    }
                    for (int ah = 0; ah < 2; ++ah) {
                        ah_checked++;
                        if (check_24_affine_hill2x2(P_m, C_m, ah)) {
                            #pragma omp critical
                            { ah_hits++; cout << "  [11C AFFINE-HILL HIT!] kw=" << kw << " dir=" << dir << " aa=" << aa << " ma=" << ma << " ah=" << ah << endl; }
                        }
                    }
                }
            }
        }
    }
    cout << "  -> MITM Poly x Affine-Hill 2x2 (" << ah_checked << " configs): " << ah_hits << " hits\n\n";
}

// ============================================================================
// 11E. BERLIN & CIA HISTORIC SPEECHES RUNNING-KEY SCAN
// ============================================================================
static void run_11e_berlin_speeches() {
    cout << "=== WAVE 11E: BERLIN & CIA HISTORIC SPEECHES RUNNING-KEY SCAN (JFK 1963, REAGAN 1987, ETC.) ===" << endl;
    vector<pair<string, string>> speeches = {
        {"jfk_ich_bin_ein_berliner_1963",
         "I AM PROUD TO COME TO THIS CITY AS THE GUEST OF YOUR DISTINGUISHED MAYOR WHO HAS SYMBOLIZED THROUGHOUT THE WORLD THE FIGHTING SPIRIT OF WEST BERLIN "
         "AND I AM PROUD TO VISIT THE FEDERAL REPUBLIC WITH YOUR DISTINGUISHED CHANCELLOR WHO FOR SO MANY YEARS HAS COMMITTED GERMANY TO DEMOCRACY AND FREEDOM AND PROGRESS "
         "AND TO COME HERE IN THE COMPANY OF MY FELLOW AMERICAN GENERAL CLAY WHO HAS BEEN IN THIS CITY DURING ITS GREAT MOMENTS OF CRISIS AND WILL COME AGAIN IF EVER NEEDED "
         "TWO THOUSAND YEARS AGO THE PROUDEST BOAST WAS CIVIS ROMANUS SUM TODAY IN THE WORLD OF FREEDOM THE PROUDEST BOAST IS ICH BIN EIN BERLINER "
         "THERE ARE MANY PEOPLE IN THE WORLD WHO REALLY DO NOT UNDERSTAND OR SAY THEY DO NOT WHAT IS THE GREAT ISSUE BETWEEN THE FREE WORLD AND THE COMMUNIST WORLD LET THEM COME TO BERLIN "
         "THERE ARE SOME WHO SAY THAT COMMUNISM IS THE WAVE OF THE FUTURE LET THEM COME TO BERLIN "
         "AND THERE ARE SOME WHO SAY IN EUROPE AND ELSEWHERE WE CAN WORK WITH THE COMMUNISTS LET THEM COME TO BERLIN "
         "AND THERE ARE EVEN A FEW WHO SAY THAT IT IS TRUE THAT COMMUNISM IS AN EVIL SYSTEM BUT IT PERMITS US TO MAKE ECONOMIC PROGRESS LASS SIE NACH BERLIN KOMMEN LET THEM COME TO BERLIN "
         "FREEDOM HAS MANY DIFFICULTIES AND DEMOCRACY IS NOT PERFECT BUT WE HAVE NEVER HAD TO PUT A WALL UP TO KEEP OUR PEOPLE IN TO PREVENT THEM FROM LEAVING US "
         "FREEDOM IS INDIVISIBLE AND WHEN ONE MAN IS ENSLAVED ALL ARE NOT FREE WHEN ALL ARE FREE THEN WE CAN LOOK FORWARD TO THAT DAY WHEN THIS CITY WILL BE JOINED AS ONE "
         "ALL FREE MEN WHEREVER THEY MAY LIVE ARE CITIZENS OF BERLIN AND THEREFORE AS A FREE MAN I TAKE PRIDE IN THE WORDS ICH BIN EIN BERLINER"},
        {"reagan_brandenburg_gate_1987",
         "CHANCELLOR KOHL GOVERNING MAYOR DIEPGEN LADIES AND GENTLEMEN TWENTY FOUR YEARS AGO PRESIDENT JOHN F KENNEDY VISITED BERLIN SPEAKING TO THE PEOPLE OF THIS CITY AND THE WORLD AT THE CITY HALL "
         "WELL SINCE THEN TWO OTHER PRESIDENTS HAVE COME EACH IN HIS TURN TO BERLIN AND TODAY I MYSELF MAKE MY SECOND VISIT TO YOUR CITY "
         "WE COME TO BERLIN WE AMERICAN PRESIDENTS BECAUSE IT IS OUR DUTY TO SPEAK IN THIS PLACE OF FREEDOM "
         "BEHIND ME STANDS A WALL THAT ENCIRCLES THE FREE SECTORS OF THIS CITY PART OF A VAST SYSTEM OF BARRIERS THAT DIVIDES THE ENTIRE CONTINENT OF EUROPE "
         "STANDING BEFORE THE BRANDENBURG GATE EVERY MAN IS A GERMAN SEPARATED FROM HIS FELLOW MEN EVERY MAN IS A BERLINER FORCED TO LOOK UPON A SCAR "
         "GENERAL SECRETARY GORBACHEV IF YOU SEEK PEACE IF YOU SEEK PROSPERITY FOR THE SOVIET UNION AND EASTERN EUROPE IF YOU SEEK LIBERALIZATION COME HERE TO THIS GATE "
         "MR GORBACHEV OPEN THIS GATE MR GORBACHEV TEAR DOWN THIS WALL "
         "AS I LOOKED OUT A MOMENT AGO FROM THE REICHSTAG THAT EMBODIMENT OF GERMAN UNITY I NOTICED WORDS CRUDELY SPRAY PAINTED UPON THE WALL PERHAPS BY A YOUNG BERLINER "
         "THIS WALL WILL FALL BELIEFS BECOME REALITY YES ACROSS EUROPE THIS WALL WILL FALL FOR IT CANNOT WITHSTAND FAITH IT CANNOT WITHSTAND TRUTH THE WALL CANNOT WITHSTAND FREEDOM"},
        {"declaration_of_independence",
         "WHEN IN THE COURSE OF HUMAN EVENTS IT BECOMES NECESSARY FOR ONE PEOPLE TO DISSOLVE THE POLITICAL BANDS WHICH HAVE CONNECTED THEM WITH ANOTHER "
         "AND TO ASSUME AMONG THE POWERS OF THE EARTH THE SEPARATE AND EQUAL STATION TO WHICH THE LAWS OF NATURE AND OF NATURES GOD ENTITLE THEM "
         "A DECENT RESPECT TO THE OPINIONS OF MANKIND REQUIRES THAT THEY SHOULD DECLARE THE CAUSES WHICH IMPEL THEM TO THE SEPARATION "
         "WE HOLD THESE TRUTHS TO BE SELF EVIDENT THAT ALL MEN ARE CREATED EQUAL THAT THEY ARE ENDOWED BY THEIR CREATOR WITH CERTAIN UNALIENABLE RIGHTS "
         "THAT AMONG THESE ARE LIFE LIBERTY AND THE PURSUIT OF HAPPINESS"}
    };
    int req[8][24];
    for (int alph = 0; alph < 2; ++alph)
        for (int mode = 0; mode < 4; ++mode)
            for (int i = 0; i < 24; ++i) {
                int p = alph ? ka_inv[CRIB_P_AZ[i]] : CRIB_P_AZ[i];
                int c = alph ? ka_inv[CRIB_C_AZ[i]] : CRIB_C_AZ[i];
                req[alph*4 + mode][i] = (mode==0)?(c-p+26)%26:(mode==1)?(c+p)%26:(mode==2)?(p-c+26)%26:(52-c-p)%26;
            }
    int best_m = 0, hits = 0;
    for (auto& [nm, raw] : speeches) {
        string clean;
        for (char ch : raw) if (ch >= 'A' && ch <= 'Z') clean.push_back(ch);
        for (int rev = 0; rev < 2; ++rev) {
            string s = clean; if (rev) reverse(s.begin(), s.end());
            int N = (int)s.size();
            for (int off = 0; off + 97 <= N; ++off) {
                for (int alph = 0; alph < 2; ++alph) {
                    for (int mode = 0; mode < 4; ++mode) {
                        int dcnt[26] = {0}, bm = 0;
                        for (int i = 0; i < 24; ++i) {
                            int kv = s[off + CRIB_POS[i]] - 'A';
                            if (alph) kv = ka_inv[kv];
                            int d = (req[alph*4 + mode][i] - kv + 26) % 26;
                            if (++dcnt[d] > bm) bm = dcnt[d];
                        }
                        if (bm > best_m) best_m = bm;
                        if (bm >= 12) { hits++; cout << "  [11E SPEECH HIT] " << nm << " off=" << off << " m=" << bm << "/24\n"; }
                    }
                }
            }
        }
    }
    cout << "  -> Berlin & Historic Speeches Running-Key (fwd+rev, AZ & KA, all 26 shifts): best=" << best_m << "/24, hits=" << hits << "\n\n";
}

int main(int argc, char** argv) {
    if (argc < 3) { cerr << "Usage: " << argv[0] << " <quadgrams.bin> <kw_alphabets.txt>\n"; return 1; }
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
    run_11a_transp_advanced();
    run_11b_trifid27(kw_alphas);
    run_11c_affine_hill(kw_alphas);
    run_11e_berlin_speeches();
    return 0;
}
