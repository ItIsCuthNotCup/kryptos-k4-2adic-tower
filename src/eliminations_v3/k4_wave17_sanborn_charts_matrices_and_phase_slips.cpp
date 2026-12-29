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
#include <unordered_set>
#include <vector>

using namespace std;

// ============================================================================
// WAVE 17: CREATOR-ANCHORED SANBORN PHYSICAL CHARTS, DOUBLE/TRIPLE K3-STYLE
//          MATRICES, EXACT 26! LINEAR/QUADRATIC DRIFT, EXACT GF(2)xGF(13)
//          TWO-KEY ADDITIVE POLY (UP TO P1+P2<=22, INCL. 3x7=21), & K2-STYLE
//          PHASE-SLIP / TYPO-TOLERANT RESCUE SWEEP.
//
// Primary-source provenance:
//  - 17A: Sanborn 2005 CNN ("You take that chart and you flip it"), IMG_1223
//         mirror-reversed copper tableau, IMG_1340 extra 'L' on Row N, IMG_1569
//         ("Beaufort cipher, Compass cipher, Morse code, Alphabet code").
//  - 17B: Exact 26! S(P_i) +/- K_{i mod P} + d*i (+ e*i^2), targeting the
//         kryptosbot.com Dec 2026 Lean C_i+i (mod 2) & our (C_i+7i) mod 2^k tower.
//  - 17C: Exact GF(2) x GF(13) linear solver for ALL 26^{P1+P2} additive
//         two-key pairs (K1[i mod P1] +/- K2[i mod P2]) including (3,7)=21
//         (YAR x KRYPTOS / Bean HistoCrypt 2021 width-21).
//  - 17D: Sanborn 2005 CNN ("double matrixes and triple matrixes ... and then
//         went back to this table [Vigenere]"), IMG_1531 (?->J, 98 chars = 7x14),
//         padded/ragged 96..105 rectangles x AZ/KA/exact 26! in BOTH orders.
//  - 17E: K2 omitted-'S' phase-slip (Delta in [-4..+4] between cribs) & <=2
//         Sanborn hand-transcription typos across periodic poly, autokey, & Gromark.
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

// ============================================================================
// EXACT 26! PERIODIC SOLVER:
// Checks if there exists a bijection S: Z_26 -> Z_26 and key K[0..P-1] such that
//   mode 0 (Q2/Vig):   inv_c[ct[i]] = (S[pt[i]] + K[i%P]) mod 26
//   mode 1 (Q2/Beau):  inv_c[ct[i]] = (K[i%P] - S[pt[i]]) mod 26
// (Note: Q1 is dual: ct -> S^{-1}(inv_c[pt] +/- K), handled by swapping roles!)
// Returns true iff consistent (graph-connected-component exact verification).
// ============================================================================
static bool exact_26fact_periodic(const int* ct, int n, const vector<CribPt>& cribs,
                                  const array<int, 26>& inv_c, int P, int mode,
                                  bool is_q1, double& out_ic) {
    // For Q2 (mode 0): u_i = inv_c[ct[i]], u_i - S[p_i] = K[r_i] (mod 26)
    //   => For same residue r: S[p_i] - S[p_j] = u_i - u_j (mod 26)
    // For Q2 (mode 1): u_i + S[p_i] = K[r_i] (mod 26)
    //   => For same residue r: S[p_i] - S[p_j] = -(u_i - u_j) (mod 26)
    // For Q1 (mode 0): inv_c[p_i] + K[r_i] = S_inv[ct[i]]
    //   => For same residue r: S_inv[c_i] - S_inv[c_j] = v_i - v_j (mod 26)
    // Build difference graph on 26 letter vertices + 26 residue vertices?
    // Even simpler and exact: bipartite graph between letters L (0..25) and residues R (0..P-1)!
    // Equation:
    //   Q2 mode 0: K[r] + S[p] = u  =>  S[p] = u - K[r], K[r] = u - S[p]
    //   Q2 mode 1: K[r] - S[p] = u  =>  S[p] = K[r] - u, K[r] = u + S[p]
    //   Q1 mode 0: S_inv[c] - K[r] = v => S_inv[c] = v + K[r], K[r] = S_inv[c] - v
    //   Q1 mode 1: K[r] - S_inv[c] = v => S_inv[c] = K[r] - v, K[r] = v + S_inv[c]
    // For each connected component, assigning one root variable fixes all others in that component!
    // Check cycle consistency AND injectivity of S (within every component of letters, no two distinct letters get equal S value).
    // Note: across disconnected components, S values can be shifted freely by any constant offset;
    // since there are <= 13 distinct letters in cribs, collisions across components can always be avoided
    // unless a single component already forces two distinct letters to collide OR >26 values (impossible).
    struct Edge { int to; int val; }; // val = u (or v)
    vector<vector<Edge>> adjL(26), adjR(P);
    for (auto& cp : cribs) {
        int r = cp.pos % P;
        int L = is_q1 ? ct[cp.pos] : cp.pt;
        int rhs = is_q1 ? inv_c[cp.pt] : inv_c[ct[cp.pos]];
        adjL[L].push_back({r, rhs});
        adjR[r].push_back({L, rhs});
    }
    int valL[26]; fill(begin(valL), end(valL), -1);
    int valR[32]; fill(begin(valR), end(valR), -1);
    int compR[32]; fill(begin(compR), end(compR), -1);
    int cid = 0;

    for (int startL = 0; startL < 26; ++startL) {
        if (adjL[startL].empty() || valL[startL] != -1) continue;
        // BFS from startL with valL[startL] = 0
        vector<int> compLetters;
        vector<pair<int,int>> q; // (type: 0=L, 1=R; id)
        valL[startL] = 0;
        compLetters.push_back(startL);
        q.push_back({0, startL});
        size_t head = 0;
        while (head < q.size()) {
            auto [tp, u] = q[head++];
            if (tp == 0) {
                for (auto& e : adjL[u]) {
                    int expectedR;
                    if (!is_q1) {
                        expectedR = (mode == 0) ? mod26(e.val - valL[u]) : mod26(e.val + valL[u]);
                    } else {
                        expectedR = (mode == 0) ? mod26(valL[u] - e.val) : mod26(valL[u] + e.val);
                    }
                    if (valR[e.to] != -1) {
                        if (valR[e.to] != expectedR) return false;
                    } else {
                        valR[e.to] = expectedR;
                        compR[e.to] = cid;
                        q.push_back({1, e.to});
                    }
                }
            } else {
                for (auto& e : adjR[u]) {
                    int expectedL;
                    if (!is_q1) {
                        expectedL = (mode == 0) ? mod26(e.val - valR[u]) : mod26(valR[u] - e.val);
                    } else {
                        expectedL = (mode == 0) ? mod26(e.val + valR[u]) : mod26(valR[u] - e.val);
                    }
                    if (valL[e.to] != -1) {
                        if (valL[e.to] != expectedL) return false;
                    } else {
                        valL[e.to] = expectedL;
                        compLetters.push_back(e.to);
                        q.push_back({0, e.to});
                    }
                }
            }
        }
        // Injectivity check within this connected component of letters
        bool used[26] = {};
        for (int l : compLetters) {
            if (used[valL[l]]) return false;
            used[valL[l]] = true;
        }
        cid++;
    }
    // Compute lower-bound / largest-component IC if Q2 and all residues covered in 1 component
    out_ic = 0.0;
    if (!is_q1 && cid == 1) {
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

// ============================================================================
// GF(p) LINEAR CONSISTENCY & SOLVER (Exact for p=2 and p=13 -> exact mod 26!)
// Solves A * x = b (mod p), where A is M x N (M <= 32, N <= 32).
// Returns true iff consistent, and fills one solution x[0..N-1] + nullity.
// ============================================================================
static bool solve_mod_p(const vector<vector<int>>& A_in, const vector<int>& b_in,
                        int p, vector<int>& x_out, int& nullity) {
    int M = (int)A_in.size();
    int N = (int)A_in[0].size();
    vector<vector<int>> mat(M, vector<int>(N + 1));
    for (int i = 0; i < M; ++i) {
        for (int j = 0; j < N; ++j) mat[i][j] = ((A_in[i][j] % p) + p) % p;
        mat[i][N] = ((b_in[i] % p) + p) % p;
    }
    auto inv_p = [&](int a) -> int {
        a = ((a % p) + p) % p;
        for (int y = 1; y < p; ++y) if ((a * y) % p == 1) return y;
        return 0;
    };
    vector<int> pivot_col(M, -1);
    int row = 0;
    for (int col = 0; col < N && row < M; ++col) {
        int sel = -1;
        for (int r = row; r < M; ++r) if (mat[r][col] != 0) { sel = r; break; }
        if (sel == -1) continue;
        swap(mat[row], mat[sel]);
        int inv = inv_p(mat[row][col]);
        for (int c = col; c <= N; ++c) mat[row][c] = (mat[row][c] * inv) % p;
        for (int r = 0; r < M; ++r) {
            if (r != row && mat[r][col] != 0) {
                int f = mat[r][col];
                for (int c = col; c <= N; ++c) {
                    mat[r][c] = (mat[r][c] - f * mat[row][c]) % p;
                    if (mat[r][c] < 0) mat[r][c] += p;
                }
            }
        }
        pivot_col[row] = col;
        row++;
    }
    for (int r = row; r < M; ++r) {
        if (mat[r][N] != 0) return false;
    }
    x_out.assign(N, 0);
    for (int r = 0; r < row; ++r) {
        if (pivot_col[r] != -1) x_out[pivot_col[r]] = mat[r][N];
    }
    nullity = N - row;
    return true;
}

static inline int crt_2_13(int r2, int r13) {
    // x = r13 (mod 13), x = r2 (mod 2)
    return ((r13 & 1) == (r2 & 1)) ? r13 : (r13 + 13);
}

// ============================================================================
// BUILD EXACT 26x26 COPPER TABLEAU (NORMAL & WITH EXTRA 'L' ON ROW 'N')
// On Kryptos copper right panel:
//   Row 0 ('A'): KRYPTOSABCDEFGHIJLMNQUVWXZKRYP
//   ...
//   Row 13 ('N'): NGHIJLMNQUVWXZKRYPTOSABCDEFGHIJL  (31 body chars! Wait: N is label,
//                 body has extra L at col 30, OR in standard 26-col reading row N
//                 starts with G? Let's verify exact sculpture rows!)
// On the sculpture (scirealm.org verified):
//   Top header:    ABCDEFGHIJKLMNOPQRSTUVWXYZABCD (30 chars)
//   Row 0  (A):  A KRYPTOSABCDEFGHIJLMNQUVWXZKRYP  (col 0=K -> KA shift 0)
//   Row 1  (B):  B RYPTOSABCDEFGHIJLMNQUVWXZKRYPT  (KA shift 1)
//   ...
//   Row 12 (M):  M FGHIJLMNQUVWXZKRYPTOSABCDEFGHI  (KA shift 12)
//   Row 13 (N):  N GHIJLMNQUVWXZKRYPTOSABCDEFGHIJL (31 chars: extra L at end!)
//   Row 14 (O):  O HIJLMNQUVWXZKRYPTOSABCDEFGHIJL  (KA shift 14 -> ends in JL)
//   ...
//   Row 25 (Z):  Z ZKRYPTOSABCDEFGHIJLMNQUVWXZKRY  (KA shift 25)
// Wait: Row N has 31 body letters (cols 0..30), where cols 0..25 are KA shifted by 13,
// AND cols 26..30 are HIJL? Wait: shift 13 of KA = GHIJLMNQUVWXZKRYPTOSABCDEF (26 chars),
// then cols 26..30 = G, H, I, J, L (31 chars instead of 30 — an extra L at col 30!).
// So if you FLIP/MIRROR the 30/31-wide carved copper tableau horizontally (left<->right),
// Row N shifts by 1 relative to all other rows because it's 31 wide instead of 30!
// ============================================================================
static array<array<int, 26>, 26> build_tableau_d4(bool use_extra_L_copper, int d4_op, bool use_az_base) {
    // First build 26x30 (or 31 for row 13) raw carved rows
    vector<vector<int>> rows(26);
    for (int r = 0; r < 26; ++r) {
        int len = (use_extra_L_copper && r == 13) ? 31 : 30;
        rows[r].resize(len);
        for (int c = 0; c < len; ++c) {
            int idx = (r + c) % 26;
            rows[r][c] = use_az_base ? idx : KA_ENC[idx];
        }
        // In actual Kryptos Row N: GHIJLMNQUVWXZKRYPTOSABCDEFGHIJL
        // Check: KA[13] = G, KA[14] = H, ..., KA[25] = Z, KA[0]=K..KA[12]=F,
        // col 26 = KA[13]=G, col 27=H, col 28=I, col 29=J, col 30=L (KA[17]=L!).
        // That's exact!
        if (use_extra_L_copper && r == 13) {
            // Double check: KA = K(0)R(1)Y(2)P(3)T(4)O(5)S(6)A(7)B(8)C(9)D(10)E(11)F(12)
            //                    G(13)H(14)I(15)J(16)L(17)M(18)N(19)Q(20)U(21)V(22)W(23)X(24)Z(25)
            // Shift 13: col 0=G, ..., col 25=F, col 26=G, col 27=H, col 28=I, col 29=J, col 30=L!
            // Notice: if taken from RIGHT edge (mirrored), col 0 of mirrored row 13 is L instead of J!
        }
    }
    // Extract 26x26 matrix according to d4_op (0..7)
    // For horizontal mirror on extra_L_copper, take last 26 chars reversed!
    array<array<int, 26>, 26> base{};
    bool take_right = use_extra_L_copper && (d4_op == 2 || d4_op == 3 || d4_op == 4 || d4_op == 7);
    for (int r = 0; r < 26; ++r) {
        int len = (int)rows[r].size();
        for (int c = 0; c < 26; ++c) {
            base[r][c] = take_right ? rows[r][len - 26 + c] : rows[r][c];
        }
    }
    array<array<int, 26>, 26> T{};
    for (int r = 0; r < 26; ++r) {
        for (int c = 0; c < 26; ++c) {
            int nr = r, nc = c;
            switch (d4_op) {
                case 0: nr = r;      nc = c;      break; // identity
                case 1: nr = c;      nc = 25 - r; break; // 90 CW
                case 2: nr = 25 - r; nc = 25 - c; break; // 180
                case 3: nr = 25 - c; nc = r;      break; // 270 CW
                case 4: nr = r;      nc = 25 - c; break; // mirror H (copper back side!)
                case 5: nr = 25 - r; nc = c;      break; // mirror V
                case 6: nr = c;      nc = r;      break; // transpose
                case 7: nr = 25 - c; nc = 25 - r; break; // anti-transpose
            }
            T[nr][nc] = base[r][c];
        }
    }
    return T;
}

// ============================================================================
// K3-STYLE MATRIX PERMUTATION GENERATOR (Ragged & Padded Rectangles)
// ============================================================================
static vector<int> make_matrix_perm(int N, int W, int op, int pad_total, bool pad_front) {
    // Write indices 0..N-1 into a grid of width W (total cells = pad_total >= N).
    // Empty cells are marked -1. Apply op (0..7) and read out real indices.
    int H = (pad_total + W - 1) / W;
    vector<vector<int>> g(H, vector<int>(W, -1));
    int offset = pad_front ? (pad_total - N) : 0;
    for (int i = 0; i < N; ++i) {
        int pos = i + offset;
        g[pos / W][pos % W] = i;
    }
    vector<int> perm;
    perm.reserve(N);
    auto emit = [&](int r, int c) {
        if (g[r][c] != -1) perm.push_back(g[r][c]);
    };
    switch (op) {
        case 0: // 90 deg CW: cols left-to-right, rows bottom-to-top (exact K3!)
            for (int c = 0; c < W; ++c)
                for (int r = H - 1; r >= 0; --r) emit(r, c);
            break;
        case 1: // 90 deg CCW: cols right-to-left, rows top-to-bottom
            for (int c = W - 1; c >= 0; --c)
                for (int r = 0; r < H; ++r) emit(r, c);
            break;
        case 2: // transpose: cols left-to-right, rows top-to-bottom
            for (int c = 0; c < W; ++c)
                for (int r = 0; r < H; ++r) emit(r, c);
            break;
        case 3: // anti-transpose: cols right-to-left, rows bottom-to-top
            for (int c = W - 1; c >= 0; --c)
                for (int r = H - 1; r >= 0; --r) emit(r, c);
            break;
        case 4: // 180 deg: rows bottom-to-top, cols right-to-left
            for (int r = H - 1; r >= 0; --r)
                for (int c = W - 1; c >= 0; --c) emit(r, c);
            break;
        case 5: // flip-H: rows top-to-bottom, cols right-to-left
            for (int r = 0; r < H; ++r)
                for (int c = W - 1; c >= 0; --c) emit(r, c);
            break;
        case 6: // flip-V: rows bottom-to-top, cols left-to-right
            for (int r = H - 1; r >= 0; --r)
                for (int c = 0; c < W; ++c) emit(r, c);
            break;
        case 7: // vertical boustrophedon (down col 0, up col 1, ...)
            for (int c = 0; c < W; ++c) {
                if ((c & 1) == 0) { for (int r = 0; r < H; ++r) emit(r, c); }
                else              { for (int r = H - 1; r >= 0; --r) emit(r, c); }
            }
            break;
    }
    assert((int)perm.size() == N);
    return perm;
}

static vector<int> compose_perm(const vector<int>& a, const vector<int>& b) {
    int n = (int)a.size();
    vector<int> c(n);
    for (int i = 0; i < n; ++i) c[i] = a[b[i]];
    return c;
}

static vector<int> invert_perm(const vector<int>& p) {
    int n = (int)p.size();
    vector<int> inv(n);
    for (int i = 0; i < n; ++i) inv[p[i]] = i;
    return inv;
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

static bool check_autokey_basic(const int* ct, int n, const vector<CribPt>& cribs,
                                const array<int, 26>& inv_a, int L, int mode, bool is_ctak) {
    int known_pt[128]; fill(begin(known_pt), end(known_pt), -1);
    for (auto& cp : cribs) known_pt[cp.pos] = cp.pt;
    for (auto& cp : cribs) {
        int i = cp.pos;
        if (i < L) continue;
        int prev_src = is_ctak ? ct[i - L] : known_pt[i - L];
        if (prev_src == -1) continue;
        int k = inv_a[prev_src];
        int p = inv_a[cp.pt];
        int c_exp = (mode == 0) ? mod26(p + k) : (mode == 1 ? mod26(k - p) : mod26(p - k));
        if (inv_a[ct[i]] != c_exp) return false;
    }
    (void)n;
    return true;
}

// ============================================================================
// MAIN
// ============================================================================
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

    // Load keyword alphabets (optional)
    vector<array<int, 26>> kw_invs;
    vector<string> kw_names;
    if (!kw_path.empty()) {
        ifstream kf(kw_path);
        string line;
        while (getline(kf, line)) {
            if (line.size() >= 26) {
                array<int, 26> inv{};
                bool ok = true;
                int seen = 0;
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
    // WAVE 17A: EXACT 26x31 CARVED COPPER TABLEAU (WITH EXTRA 'L' ON ROW N)
    //           + ALL 8 DIHEDRAL SHEET FLIPS + COMPASS-BEARING TABLEAU WALKS
    // ========================================================================
    cout << "=== WAVE 17A: FLIPPED / MIRRORED / EXTRA-L COPPER TABLEAU & COMPASS WALKS ===\n";
    {
        // M10 Positive Control 17A: Encrypt K4_CRIBS using Horizontal-Mirrored Extra-L Copper Tableau, period 7
        auto T_ctrl = build_tableau_d4(true, 4, false); // Mirror-H extra-L KA copper tableau!
        int key_ctrl[7] = {10, 17, 24, 15, 19, 14, 18}; // KRYPTOS
        array<int, 97> syn_ct{};
        for (int i = 0; i < 97; ++i) syn_ct[i] = (i * 7 + 3) % 26;
        for (auto& cp : K4_CRIBS) syn_ct[cp.pos] = T_ctrl[key_ctrl[cp.pos % 7]][cp.pt];
        // Verify detector recovers period 7 on mirror-H extra-L tableau
        bool found_ctrl = false;
        for (int P = 1; P <= 12; ++P) {
            bool ok = true;
            int kmap[32]; fill(begin(kmap), end(kmap), -1);
            for (auto& cp : K4_CRIBS) {
                int r = cp.pos % P;
                int matched_row = -1;
                for (int row = 0; row < 26; ++row) {
                    if (T_ctrl[row][cp.pt] == syn_ct[cp.pos]) { matched_row = row; break; }
                }
                if (matched_row == -1 || (kmap[r] != -1 && kmap[r] != matched_row)) { ok = false; break; }
                kmap[r] = matched_row;
            }
            if (ok && P == 7) found_ctrl = true;
        }
        assert(found_ctrl);
        cout << "  M10 Control 17A (Mirror-H Extra-L Copper Tableau P=7): PASS\n";

        long long tested_17a = 0, hits_poly_le15 = 0, hits_poly_eng = 0, hits_ak_ge6 = 0, hits_compass = 0;
        double best_17a_qg = -99.0; string best_17a_desc;
        // 1. All 8 D4 orientations x {normal, extra_L} x {KA, AZ} x {row=K/col=P, row=P/col=K} x {P=1..20}
        //    + {index in AZ vs index in KA for row/col headers!}
        for (int extraL = 0; extraL < 2; ++extraL) {
            for (int use_az = 0; use_az < 2; ++use_az) {
                for (int d4 = 0; d4 < 8; ++d4) {
                    auto T = build_tableau_d4(extraL == 1, d4, use_az == 1);
                    for (int swap_rc = 0; swap_rc < 2; ++swap_rc) {
                        for (int hdr_ka = 0; hdr_ka < 2; ++hdr_ka) {
                            const auto& hdr = (hdr_ka == 0) ? AZ_INV : KA_INV;
                            uint32_t valid_k[26][26] = {};
                            int dec_tbl[26][26];
                            for (int k = 0; k < 26; ++k) fill(begin(dec_tbl[k]), end(dec_tbl[k]), -1);
                            for (int k = 0; k < 26; ++k) {
                                for (int p = 0; p < 26; ++p) {
                                    int r = swap_rc ? hdr[p] : k;
                                    int c = swap_rc ? k : hdr[p];
                                    int ch = T[r][c];
                                    valid_k[p][ch] |= (1u << k);
                                    dec_tbl[k][ch] = p;
                                }
                            }
                            for (int P = 1; P <= 20; ++P) {
                                tested_17a++;
                                uint32_t mask[24];
                                fill(begin(mask), end(mask), (1u << 26) - 1u);
                                bool ok = true;
                                for (auto& cp : K4_CRIBS) {
                                    int r = cp.pos % P;
                                    mask[r] &= valid_k[cp.pt][K4[cp.pos]];
                                    if (mask[r] == 0) { ok = false; break; }
                                }
                                if (ok) {
                                    if (P <= 15) hits_poly_le15++;
                                    // Pick first valid key per residue and check full-text quadgram if all P residues covered
                                    int key[24]; bool full = true;
                                    for (int r = 0; r < P; ++r) {
                                        if (mask[r] == ((1u << 26) - 1u)) { full = false; key[r] = 0; }
                                        else key[r] = __builtin_ctz(mask[r]);
                                    }
                                    if (full) {
                                        int dec[97]; bool dec_ok = true;
                                        for (int i = 0; i < 97; ++i) {
                                            dec[i] = dec_tbl[key[i % P]][K4[i]];
                                            if (dec[i] < 0) { dec_ok = false; break; }
                                        }
                                        if (dec_ok) {
                                            double qg = qg_score(dec, 97);
                                            if (qg > best_17a_qg) {
                                                best_17a_qg = qg;
                                                best_17a_desc = "extraL=" + to_string(extraL) + " az=" + to_string(use_az) +
                                                    " d4=" + to_string(d4) + " P=" + to_string(P) + " PT=" + to_str(dec, 97);
                                            }
                                            if (qg > -5.5) hits_poly_eng++;
                                        }
                                    }
                                }
                            }
                            // Autokey L=1..14 on this flipped/extra-L tableau (require >=6 actual crib checks!)
                            int known_pt[97]; fill(begin(known_pt), end(known_pt), -1);
                            for (auto& cp : K4_CRIBS) known_pt[cp.pos] = cp.pt;
                            for (int is_ctak = 0; is_ctak < 2; ++is_ctak) {
                                for (int L = 1; L <= 14; ++L) {
                                    tested_17a++;
                                    bool ok = true; int n_chk = 0;
                                    for (auto& cp : K4_CRIBS) {
                                        if (cp.pos < L) continue;
                                        int prev = is_ctak ? K4[cp.pos - L] : known_pt[cp.pos - L];
                                        if (prev == -1) continue;
                                        n_chk++;
                                        int k_idx = hdr[prev];
                                        if (!(valid_k[cp.pt][K4[cp.pos]] & (1u << k_idx))) { ok = false; break; }
                                    }
                                    if (ok && n_chk >= 6) hits_ak_ge6++;
                                }
                            }
                        }
                    }
                }
            }
        }
        // 2. Compass-Bearing Tableau Walks (IMG_1569 "Compass cipher") on mirrored extra-L copper tableau:
        for (int dr = -2; dr <= 2; ++dr) {
            for (int dc = -2; dc <= 2; ++dc) {
                if (dr == 0 && dc == 0) continue;
                for (int use_az = 0; use_az < 2; ++use_az) {
                    const auto& invA = use_az ? AZ_INV : KA_INV;
                    auto T = build_tableau_d4(true, 4, use_az == 1);
                    for (int P = 1; P <= 15; ++P) {
                        tested_17a++;
                        uint32_t mask[20];
                        fill(begin(mask), end(mask), (1u << 26) - 1u);
                        bool ok = true;
                        for (auto& cp : K4_CRIBS) {
                            uint32_t vm = 0;
                            int pc = invA[cp.pt];
                            for (int k = 0; k < 26; ++k) {
                                int rr = mod26(k + cp.pos * dr);
                                int cc = mod26(pc + cp.pos * dc);
                                if (T[rr][cc] == K4[cp.pos]) vm |= (1u << k);
                            }
                            mask[cp.pos % P] &= vm;
                            if (mask[cp.pos % P] == 0) { ok = false; break; }
                        }
                        if (ok) hits_compass++;
                    }
                }
            }
        }
        cout << "  Wave 17A complete: tested=" << tested_17a
             << " configs (8 D4 copper flips x extra-L x compass bearings x P=1..20 & autokey L=1..14)"
             << ", poly(P<=15)=" << hits_poly_le15 << ", poly_English(qg>-5.5)=" << hits_poly_eng
             << ", autokey(>=6 checks)=" << hits_ak_ge6 << ", compass(P<=15)=" << hits_compass << "\n";
        if (!best_17a_desc.empty()) cout << "        best_17a: qg=" << fixed << setprecision(3) << best_17a_qg << " " << best_17a_desc << "\n";
    }

    // ========================================================================
    // WAVE 17B: EXACT 26! ARBITRARY SUBSTITUTION S(P_i) + PERIODIC KEY K_{i%P}
    //           + LINEAR DRIFT d*i (+ QUADRATIC e*i^2)
    //           Directly tests kryptosbot C_i+i (mod 2) & our (C_i+7i) mod 2^k!
    // ========================================================================
    cout << "\n=== WAVE 17B: EXACT 26! ARBITRARY S(P_i) + PERIODIC K + LINEAR/QUADRATIC DRIFT ===\n";
    {
        // M10 Positive Control 17B: Arbitrary 26! S(P_i) + K[i%5] - 7*i (mod 26)
        array<int, 26> S_ctrl;
        for (int i = 0; i < 26; ++i) S_ctrl[i] = (i * 11 + 5) % 26;
        int K_ctrl[5] = {2, 14, 6, 20, 8}; // even shifts -> preserves C_i + 7i mod 2!
        int syn[97];
        for (int i = 0; i < 97; ++i) syn[i] = mod26(S_ctrl[(i * 3) % 26] + K_ctrl[i % 5] - 7 * i);
        for (auto& cp : K4_CRIBS) syn[cp.pos] = mod26(S_ctrl[cp.pt] + K_ctrl[cp.pos % 5] - 7 * cp.pos);
        // De-drift by +7*i and run exact_26fact_periodic(P=5)
        int dd[97];
        for (int i = 0; i < 97; ++i) dd[i] = mod26(syn[i] + 7 * i);
        double ic_ctrl = 0.0;
        bool pass_17b = exact_26fact_periodic(dd, 97, K4_CRIBS, AZ_INV, 5, 0, false, ic_ctrl);
        assert(pass_17b);
        cout << "  M10 Control 17B (Exact 26! S(P) + K[i%5] - 7i): PASS\n";

        long long tested_17b = 0, lin_le11 = 0, lin_12_16 = 0, lin_hi_ic = 0, quad_hits = 0, quad_hi_ic = 0;
        int min_p_lin = 99;
        // Linear drift: d in 0..25, P in 1..16, mode in {0=Vig, 1=Beau}, alpha in {AZ, KA}, is_q1 in {0, 1}
        for (int alpha = 0; alpha < 2; ++alpha) {
            const auto& invA = alpha ? KA_INV : AZ_INV;
            const auto& encA = alpha ? KA_ENC : AZ_ENC;
            for (int d = 0; d < 26; ++d) {
                int dedrift[97];
                for (int i = 0; i < 97; ++i) {
                    dedrift[i] = encA[mod26(invA[K4[i]] - d * i)];
                }
                for (int is_q1 = 0; is_q1 < 2; ++is_q1) {
                    for (int mode = 0; mode < 2; ++mode) {
                        for (int P = 1; P <= 16; ++P) {
                            tested_17b++;
                            double ic = 0.0;
                            if (exact_26fact_periodic(dedrift, 97, K4_CRIBS, invA, P, mode, is_q1 == 1, ic)) {
                                if (P < min_p_lin) min_p_lin = P;
                                if (P <= 11) {
                                    lin_le11++;
                                    cout << "  [17B P<=11 CONSISTENT] alpha=" << (alpha ? "KA" : "AZ")
                                         << " d=" << d << " P=" << P << " mode=" << mode
                                         << " q1=" << is_q1 << " IC=" << fixed << setprecision(4) << ic << "\n";
                                } else {
                                    lin_12_16++;
                                }
                                if (ic > 0.055) {
                                    lin_hi_ic++;
                                    cout << "  [17B LINEAR HI-IC] alpha=" << (alpha ? "KA" : "AZ")
                                         << " d=" << d << " P=" << P << " mode=" << mode
                                         << " q1=" << is_q1 << " IC=" << fixed << setprecision(4) << ic << "\n";
                                }
                            }
                        }
                    }
                }
            }
        }
        // Quadratic drift: d*i + e*i^2 (mod 26), P in 1..9, Q2 mode in {0,1}, alpha in {AZ, KA}
        #pragma omp parallel for schedule(dynamic) reduction(+:tested_17b,quad_hits,quad_hi_ic)
        for (int e = 1; e < 26; ++e) {
            for (int d = 0; d < 26; ++d) {
                for (int alpha = 0; alpha < 2; ++alpha) {
                    const auto& invA = alpha ? KA_INV : AZ_INV;
                    const auto& encA = alpha ? KA_ENC : AZ_ENC;
                    int dedrift[97];
                    for (int i = 0; i < 97; ++i) {
                        dedrift[i] = encA[mod26(invA[K4[i]] - d * i - e * i * i)];
                    }
                    for (int mode = 0; mode < 2; ++mode) {
                        for (int P = 1; P <= 9; ++P) {
                            tested_17b++;
                            double ic = 0.0;
                            if (exact_26fact_periodic(dedrift, 97, K4_CRIBS, invA, P, mode, false, ic)) {
                                quad_hits++;
                                if (ic > 0.058) {
                                    quad_hi_ic++;
                                    #pragma omp critical
                                    cout << "  [17B QUAD SURVIVOR] alpha=" << (alpha ? "KA" : "AZ")
                                         << " d=" << d << " e=" << e << " P=" << P
                                         << " mode=" << mode << " IC=" << fixed << setprecision(4) << ic << "\n";
                                }
                            }
                        }
                    }
                }
            }
        }
        cout << "  Wave 17B complete: tested=" << tested_17b
             << " exact-26! drift models, linear(P<=11)=" << lin_le11
             << ", linear(P=12..16 underdet)=" << lin_12_16
             << " (min_P=" << min_p_lin << ", IC>0.055: " << lin_hi_ic
             << "), quad(P<=9)=" << quad_hits << " (IC>0.058: " << quad_hi_ic << ")\n";
    }

    // ========================================================================
    // WAVE 17C: EXACT ALGEBRAIC GF(2) x GF(13) TWO-KEY ADDITIVE POLYALPHABETIC
    //           K1[i mod P1] + K2[i mod P2] (mod 26) FOR ALL (P1, P2) WITH
    //           P1+P2 <= 22 (INCL. 3x7=21 YARxKRYPTOS, 7x10=70, 8x10=40!)
    //           OVER AZ, KA, AND ALL 130,407 KEYWORD-MIXED ALPHABETS!
    // ========================================================================
    cout << "\n=== WAVE 17C: EXACT GF(2)xGF(13) TWO-KEY ADDITIVE POLY (ALL 26^{P1+P2} PAIRS) ===\n";
    {
        // Build pair list: 2 <= P1 < P2 <= 14, P1 + P2 <= 21
        vector<pair<int,int>> pairs;
        for (int p1 = 2; p1 <= 10; ++p1) {
            for (int p2 = p1 + 1; p2 <= 15; ++p2) {
                if (p1 + p2 <= 21) pairs.push_back({p1, p2});
            }
        }
        // M10 Positive Control 17C: (P1=3 "YAR", P2=7 "KRYPTOS") -> effective period 21 on KA!
        {
            string k1 = "YAR", k2 = "KRYPTOS";
            int syn[97];
            for (int i = 0; i < 97; ++i) syn[i] = 0;
            for (auto& cp : K4_CRIBS) {
                int p = KA_INV[cp.pt];
                int kk = mod26(KA_INV[k1[cp.pos % 3] - 'A'] + KA_INV[k2[cp.pos % 7] - 'A']);
                syn[cp.pos] = KA_ENC[mod26(p + kk)];
            }
            vector<vector<int>> A(24, vector<int>(10, 0));
            vector<int> b(24, 0);
            for (int idx = 0; idx < 24; ++idx) {
                auto& cp = K4_CRIBS[idx];
                A[idx][cp.pos % 3] = 1;
                A[idx][3 + (cp.pos % 7)] = 1;
                b[idx] = mod26(KA_INV[syn[cp.pos]] - KA_INV[cp.pt]);
            }
            vector<int> x2, x13;
            int n2 = 0, n13 = 0;
            bool ok2 = solve_mod_p(A, b, 2, x2, n2);
            bool ok13 = solve_mod_p(A, b, 13, x13, n13);
            assert(ok2 && ok13);
            // Verify recovered sum matches true kk at all 24 cribs!
            for (auto& cp : K4_CRIBS) {
                int kk_rec = mod26(crt_2_13(x2[cp.pos % 3], x13[cp.pos % 3]) +
                                   crt_2_13(x2[3 + (cp.pos % 7)], x13[3 + (cp.pos % 7)]));
                int kk_true = mod26(KA_INV[k1[cp.pos % 3] - 'A'] + KA_INV[k2[cp.pos % 7] - 'A']);
                assert(kk_rec == kk_true);
            }
            cout << "  M10 Control 17C (GF(2)xGF(13) Exact Two-Key P1=3 YAR + P2=7 KRYPTOS = Period 21): PASS\n";
        }

        // First: ALL pairs (p1, p2) with p1+p2 <= 21 on AZ & KA x {Vig, Beau, VarBeau}
        long long tested_base = 0, hits_base = 0, eng_hits_base = 0;
        for (auto [p1, p2] : pairs) {
            int N = p1 + p2;
            vector<vector<int>> A(24, vector<int>(N, 0));
            for (int idx = 0; idx < 24; ++idx) {
                A[idx][K4_CRIBS[idx].pos % p1] = 1;
                A[idx][p1 + (K4_CRIBS[idx].pos % p2)] = 1;
            }
            for (int alpha = 0; alpha < 2; ++alpha) {
                const auto& invA = alpha ? KA_INV : AZ_INV;
                const auto& encA = alpha ? KA_ENC : AZ_ENC;
                for (int mode = 0; mode < 3; ++mode) {
                    tested_base++;
                    vector<int> b(24);
                    for (int idx = 0; idx < 24; ++idx) {
                        int c = invA[K4[K4_CRIBS[idx].pos]];
                        int p = invA[K4_CRIBS[idx].pt];
                        b[idx] = (mode == 0) ? mod26(c - p) : (mode == 1 ? mod26(c + p) : mod26(p - c));
                    }
                    vector<int> x2, x13;
                    int n2 = 0, n13 = 0;
                    if (solve_mod_p(A, b, 2, x2, n2) && solve_mod_p(A, b, 13, x13, n13)) {
                        hits_base++;
                        // Reconstruct full plaintext if nullity == 1 (only gauge freedom K1+c, K2-c!)
                        if (n2 <= 1 && n13 <= 1) {
                            int dec[97];
                            for (int i = 0; i < 97; ++i) {
                                int k1 = crt_2_13(x2[i % p1], x13[i % p1]);
                                int k2 = crt_2_13(x2[p1 + (i % p2)], x13[p1 + (i % p2)]);
                                int kk = mod26(k1 + k2);
                                int c = invA[K4[i]];
                                int pv = (mode == 0) ? mod26(c - kk) : (mode == 1 ? mod26(kk - c) : mod26(c + kk));
                                dec[i] = encA[pv];
                            }
                            double qg = qg_score(dec, 97);
                            if (qg > -5.5) {
                                eng_hits_base++;
                                cout << "  [17C BASE HIT] (" << p1 << "," << p2 << ") " << (alpha ? "KA" : "AZ")
                                     << " mode=" << mode << " qg=" << qg << " PT=" << to_str(dec, 97) << "\n";
                            }
                        }
                    }
                }
            }
        }
        cout << "  17C-Base (AZ/KA, " << pairs.size() << " pairs p1+p2<=21, 3 modes): tested=" << tested_base
             << " exact-26^{p1+p2} families, consistent=" << hits_base << ", English(qg>-5.5)=" << eng_hits_base << "\n";

        // Second: High-value coprime pairs across ALL 130,407 keyword-mixed alphabets!
        // Specifically: (3,7)=21, (4,7)=28, (5,7)=35, (6,7)=42, (3,8)=24, (5,8)=40, (7,8)=56, (3,10)=30, (7,10)=70, (8,10)=40
        vector<pair<int,int>> kw_pairs = {
            {3,7}, {4,7}, {5,7}, {6,7}, {3,8}, {5,8}, {7,8}, {3,10}, {7,10}, {8,10}, {4,9}, {5,9}, {7,9}
        };
        long long kw_tested = 0, kw_consistent = 0, kw_eng = 0;
        if (!kw_invs.empty()) {
            // Precompute nullspace check vectors (parity-check rows of A^T) over GF(2) and GF(13) for O(24) checking!
            struct ParityChecks {
                int p1, p2;
                vector<vector<int>> H2;  // each row v has v * A = 0 (mod 2)
                vector<vector<int>> H13; // each row v has v * A = 0 (mod 13)
            };
            vector<ParityChecks> pcs;
            for (auto [p1, p2] : kw_pairs) {
                int N = p1 + p2;
                // Find left nullspace of A (24 x N) = right nullspace of A^T (N x 24)
                auto compute_left_null = [&](int p) {
                    vector<vector<int>> AT(N, vector<int>(24, 0));
                    for (int idx = 0; idx < 24; ++idx) {
                        AT[K4_CRIBS[idx].pos % p1][idx] = 1;
                        AT[p1 + (K4_CRIBS[idx].pos % p2)][idx] = 1;
                    }
                    auto inv_p = [&](int a) { a = ((a % p) + p) % p; for (int y = 1; y < p; ++y) if ((a * y) % p == 1) return y; return 0; };
                    vector<int> piv_col;
                    int r = 0;
                    for (int c = 0; c < 24 && r < N; ++c) {
                        int sel = -1;
                        for (int rr = r; rr < N; ++rr) if (AT[rr][c] != 0) { sel = rr; break; }
                        if (sel == -1) continue;
                        swap(AT[r], AT[sel]);
                        int inv = inv_p(AT[r][c]);
                        for (int j = c; j < 24; ++j) AT[r][j] = (AT[r][j] * inv) % p;
                        for (int rr = 0; rr < N; ++rr) if (rr != r && AT[rr][c] != 0) {
                            int f = AT[rr][c];
                            for (int j = c; j < 24; ++j) {
                                AT[rr][j] = (AT[rr][j] - f * AT[r][j]) % p;
                                if (AT[rr][j] < 0) AT[rr][j] += p;
                            }
                        }
                        piv_col.push_back(c);
                        r++;
                    }
                    vector<bool> is_piv(24, false);
                    for (int pc : piv_col) is_piv[pc] = true;
                    vector<vector<int>> basis;
                    for (int free_c = 0; free_c < 24; ++free_c) {
                        if (is_piv[free_c]) continue;
                        vector<int> v(24, 0);
                        v[free_c] = 1;
                        for (int rr = 0; rr < r; ++rr) {
                            if (AT[rr][free_c] != 0) v[piv_col[rr]] = (p - AT[rr][free_c]) % p;
                        }
                        basis.push_back(v);
                    }
                    return basis;
                };
                pcs.push_back({p1, p2, compute_left_null(2), compute_left_null(13)});
            }

            #pragma omp parallel for schedule(dynamic, 512) reduction(+:kw_tested,kw_consistent,kw_eng)
            for (size_t wi = 0; wi < kw_invs.size(); ++wi) {
                const auto& invA = kw_invs[wi];
                int b_arr[3][24];
                for (int idx = 0; idx < 24; ++idx) {
                    int c = invA[K4[K4_CRIBS[idx].pos]];
                    int p = invA[K4_CRIBS[idx].pt];
                    b_arr[0][idx] = mod26(c - p);
                    b_arr[1][idx] = mod26(c + p);
                    b_arr[2][idx] = mod26(p - c);
                }
                for (const auto& pc : pcs) {
                    for (int mode = 0; mode < 3; ++mode) {
                        kw_tested++;
                        const int* b = b_arr[mode];
                        bool ok = true;
                        for (const auto& v : pc.H13) {
                            int sum = 0;
                            for (int j = 0; j < 24; ++j) if (v[j]) sum += v[j] * b[j];
                            if (sum % 13 != 0) { ok = false; break; }
                        }
                        if (!ok) continue;
                        for (const auto& v : pc.H2) {
                            int sum = 0;
                            for (int j = 0; j < 24; ++j) if (v[j]) sum ^= (b[j] & 1);
                            if (sum != 0) { ok = false; break; }
                        }
                        if (ok) {
                            kw_consistent++;
                            // Reconstruct & score!
                            int N = pc.p1 + pc.p2;
                            vector<vector<int>> A(24, vector<int>(N, 0));
                            vector<int> bv(b, b + 24);
                            for (int idx = 0; idx < 24; ++idx) {
                                A[idx][K4_CRIBS[idx].pos % pc.p1] = 1;
                                A[idx][pc.p1 + (K4_CRIBS[idx].pos % pc.p2)] = 1;
                            }
                            vector<int> x2, x13; int n2 = 0, n13 = 0;
                            if (solve_mod_p(A, bv, 2, x2, n2) && solve_mod_p(A, bv, 13, x13, n13)) {
                                array<int, 26> encA{};
                                for (int ch = 0; ch < 26; ++ch) encA[invA[ch]] = ch;
                                int dec[97];
                                for (int i = 0; i < 97; ++i) {
                                    int k1 = crt_2_13(x2[i % pc.p1], x13[i % pc.p1]);
                                    int k2 = crt_2_13(x2[pc.p1 + (i % pc.p2)], x13[pc.p1 + (i % pc.p2)]);
                                    int kk = mod26(k1 + k2);
                                    int c = invA[K4[i]];
                                    int pv = (mode == 0) ? mod26(c - kk) : (mode == 1 ? mod26(kk - c) : mod26(c + kk));
                                    dec[i] = encA[pv];
                                }
                                double qg = qg_score(dec, 97);
                                if (qg > -5.5) {
                                    kw_eng++;
                                    #pragma omp critical
                                    cout << "  [17C KW HIT] (" << pc.p1 << "," << pc.p2 << ") kw=" << kw_names[wi]
                                         << " mode=" << mode << " qg=" << qg << " PT=" << to_str(dec, 97) << "\n";
                                }
                            }
                        }
                    }
                }
            }
        }
        cout << "  17C-KW (13 coprime pairs incl. 3x7=21, 7x10=70, 8x10=40 x " << kw_invs.size()
             << " keyword alphabets x 3 modes): tested=" << kw_tested
             << ", consistent=" << kw_consistent << ", English(qg>-5.5)=" << kw_eng << "\n";
    }

    // ========================================================================
    // WAVE 17D: SANBORN'S 2005 CNN RECIPE — SINGLE, DOUBLE, & TRIPLE K3-STYLE
    //           MATRIX ROTATIONS (RAGGED 97 + PADDED 96/98/99/100/102/104/105
    //           + IMG_1531 98-CHAR '?->J') x AZ/KA/EXACT-26! (BOTH ORDERS!)
    // ========================================================================
    cout << "\n=== WAVE 17D: SINGLE / DOUBLE / TRIPLE K3-STYLE MATRICES x AZ/KA/EXACT-26! ===\n";
    {
        // Build deduplicated permutation catalog on 97 positions
        set<vector<int>> perm_set;
        vector<vector<int>> singles;
        // 1. Single ragged (97) for W=3..32 x 8 ops
        for (int W = 3; W <= 32; ++W) {
            for (int op = 0; op < 8; ++op) {
                auto p = make_matrix_perm(97, W, op, 97, false);
                if (perm_set.insert(p).second) singles.push_back(p);
            }
        }
        // 2. Padded rectangles (98=7x14, 99=9x11, 100=10x10/4x25/5x20, 102=6x17, 104=8x13, 105=5x21/7x15)
        vector<pair<int,int>> rect_specs = {
            {98,7}, {98,14}, {98,2}, {98,49},
            {99,9}, {99,11}, {99,3}, {99,33},
            {100,10}, {100,4}, {100,25}, {100,5}, {100,20},
            {102,6}, {102,17},
            {104,8}, {104,13},
            {105,5}, {105,21}, {105,7}, {105,15}
        };
        vector<vector<int>> rect_singles;
        for (auto [tot, W] : rect_specs) {
            for (int pf = 0; pf < 2; ++pf) {
                for (int op = 0; op < 8; ++op) {
                    auto p = make_matrix_perm(97, W, op, tot, pf == 1);
                    if (perm_set.insert(p).second) rect_singles.push_back(p);
                }
            }
        }
        // 3. DOUBLE K3-style matrices: ragged W1, W2 in [4..24, 31] x ops {0=90CW, 1=90CCW, 2=transpose, 5=flipH}
        vector<int> dbl_widths = {4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,31};
        vector<vector<int>> dbl_base;
        for (int W : dbl_widths) {
            for (int op : {0, 1, 2, 5}) dbl_base.push_back(make_matrix_perm(97, W, op, 97, false));
        }
        // Also include exact-rectangle 90CW/90CCW in double compositions!
        for (auto [tot, W] : rect_specs) {
            if (W >= 4 && W <= 25) {
                dbl_base.push_back(make_matrix_perm(97, W, 0, tot, false));
                dbl_base.push_back(make_matrix_perm(97, W, 1, tot, false));
            }
        }
        for (const auto& a : dbl_base) {
            for (const auto& b : dbl_base) {
                perm_set.insert(compose_perm(a, b));
            }
        }
        // 4. TRIPLE K3-style matrices on core widths {4,5,7,8,9,10,11,12,13,14,15,16,19,21,24,31} x 90CW/90CCW
        vector<int> tri_w = {4,5,7,8,9,10,11,12,13,14,15,16,19,21,24,31};
        vector<vector<int>> tri_base;
        for (int W : tri_w) {
            tri_base.push_back(make_matrix_perm(97, W, 0, 97, false));
            tri_base.push_back(make_matrix_perm(97, W, 1, 97, false));
        }
        // Include exact K3-like 3-stage compositions (all 16^3 = 4096 90CW triples + mixed CW/CCW on key widths)
        for (size_t i = 0; i < tri_w.size(); ++i) {
            auto p1 = make_matrix_perm(97, tri_w[i], 0, 97, false);
            for (size_t j = 0; j < tri_w.size(); ++j) {
                auto p12 = compose_perm(p1, make_matrix_perm(97, tri_w[j], 0, 97, false));
                for (size_t k = 0; k < tri_w.size(); ++k) {
                    perm_set.insert(compose_perm(p12, make_matrix_perm(97, tri_w[k], 0, 97, false)));
                }
            }
        }
        // Add inverses of all permutations so BOTH directions (Sub->Matrix AND Matrix->Sub) are symmetrically covered!
        vector<vector<int>> all_perms(perm_set.begin(), perm_set.end());
        for (const auto& p : all_perms) perm_set.insert(invert_perm(p));
        all_perms.assign(perm_set.begin(), perm_set.end());

        // M10 Positive Control 17D: Encrypt K4_CRIBS via KA Vig(P=7) -> Double K3 Matrix (7x14 90CW -> 11x9 90CW)!
        {
            auto m1 = make_matrix_perm(97, 7, 0, 98, false);
            auto m2 = make_matrix_perm(97, 11, 0, 99, false);
            auto M = compose_perm(m1, m2);
            int key7[7] = {0, 1, 2, 3, 4, 5, 6}; // KRYPTOS in KA
            int mid[97], ct_syn[97];
            for (int i = 0; i < 97; ++i) mid[i] = KA_ENC[mod26((i * 5) % 26 + key7[i % 7])];
            for (auto& cp : K4_CRIBS) mid[cp.pos] = KA_ENC[mod26(KA_INV[cp.pt] + key7[cp.pos % 7])];
            for (int i = 0; i < 97; ++i) ct_syn[i] = mid[M[i]];
            // Inverse un-transposes ct_syn back to mid!
            auto Minv = invert_perm(M);
            int un[97];
            for (int i = 0; i < 97; ++i) un[i] = ct_syn[Minv[i]];
            assert(check_poly_basic(un, K4_CRIBS, KA_INV, 7, 0));
            cout << "  M10 Control 17D (KA Vig P=7 -> Double Padded K3-Matrix 7x14 + 11x9): PASS\n";
        }

        long long poly_hits = 0, autokey_hits = 0, exact26_hi_ic = 0;
        #pragma omp parallel for schedule(dynamic, 64) reduction(+:poly_hits,autokey_hits,exact26_hi_ic)
        for (size_t pi = 0; pi < all_perms.size(); ++pi) {
            const auto& perm = all_perms[pi];
            // Case 1: Sub -> Transp (un-transpose CT via perm: mid[i] = K4[perm[i]], cribs at original pos!)
            int un[97];
            for (int i = 0; i < 97; ++i) un[i] = K4[perm[i]];
            // Case 2: Transp -> Sub (move cribs to their transposed slots: crib at pos -> pos_new = inv_perm[pos])
            vector<CribPt> t_cribs(24);
            for (int k = 0; k < 24; ++k) t_cribs[k] = {perm[K4_CRIBS[k].pos], K4_CRIBS[k].pt};

            for (int ord = 0; ord < 2; ++ord) {
                const int* ct_use = (ord == 0) ? un : K4.data();
                const auto& cr_use = (ord == 0) ? K4_CRIBS : t_cribs;
                // Periodic AZ/KA Vig/Beau/Var for P=1..16
                for (int alpha = 0; alpha < 2; ++alpha) {
                    const auto& invA = alpha ? KA_INV : AZ_INV;
                    const auto& encA = alpha ? KA_ENC : AZ_ENC;
                    for (int mode = 0; mode < 3; ++mode) {
                        for (int P = 1; P <= 16; ++P) {
                            if (check_poly_basic(ct_use, cr_use, invA, P, mode)) {
                                // Check full-text quadgram if P <= 12 (for P=13..16, some residues unconstrained; score IC/qg on covered)
                                int key[16]; fill(begin(key), end(key), -1);
                                for (auto& cp : cr_use) {
                                    int c = invA[ct_use[cp.pos]], p = invA[cp.pt];
                                    key[cp.pos % P] = (mode == 0) ? mod26(c - p) : (mode == 1 ? mod26(c + p) : mod26(p - c));
                                }
                                bool full = true;
                                for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                if (full) {
                                    int dec[97];
                                    for (int i = 0; i < 97; ++i) {
                                        int c = invA[ct_use[i]], k = key[i % P];
                                        int pv = (mode == 0) ? mod26(c - k) : (mode == 1 ? mod26(k - c) : mod26(c + k));
                                        dec[i] = encA[pv];
                                    }
                                    // If ord==1 (Transp->Sub), invert perm on dec to get original plaintext order!
                                    int pt_out[97];
                                    if (ord == 0) copy(dec, dec + 97, pt_out);
                                    else for (int i = 0; i < 97; ++i) pt_out[i] = dec[perm[i]];
                                    double qg = qg_score(pt_out, 97);
                                    if (qg > -5.5) {
                                        poly_hits++;
                                        #pragma omp critical
                                        cout << "  [17D POLY HIT] pi=" << pi << " ord=" << ord << " P=" << P
                                             << " a=" << alpha << " m=" << mode << " qg=" << qg
                                             << " PT=" << to_str(pt_out, 97) << "\n";
                                    }
                                }
                            }
                        }
                        // Autokey L=1..14
                        for (int is_ctak = 0; is_ctak < 2; ++is_ctak) {
                            for (int L = 1; L <= 14; ++L) {
                                if (check_autokey_basic(ct_use, 97, cr_use, invA, L, mode, is_ctak == 1)) {
                                    // Verify non-trivial constraints (>= 4 checked positions)
                                    int checked = 0;
                                    int kpt[97]; fill(begin(kpt), end(kpt), -1);
                                    for (auto& cp : cr_use) kpt[cp.pos] = cp.pt;
                                    for (auto& cp : cr_use) {
                                        if (cp.pos >= L && (is_ctak || kpt[cp.pos - L] != -1)) checked++;
                                    }
                                    if (checked >= 8) {
                                        autokey_hits++;
                                        #pragma omp critical
                                        cout << "  [17D AUTOKEY SURVIVOR] pi=" << pi << " ord=" << ord
                                             << " L=" << L << " ctak=" << is_ctak << " a=" << alpha
                                             << " m=" << mode << " checked=" << checked << "\n";
                                    }
                                }
                            }
                        }
                    }
                }
                // Exact 26! Q2 for P=1..10 (only on ord==0 where un-transposed CT has periodic S(P)+K)
                if (ord == 0) {
                    for (int alpha = 0; alpha < 2; ++alpha) {
                        const auto& invA = alpha ? KA_INV : AZ_INV;
                        for (int mode = 0; mode < 2; ++mode) {
                            for (int P = 1; P <= 10; ++P) {
                                double ic = 0.0;
                                if (exact_26fact_periodic(ct_use, 97, cr_use, invA, P, mode, false, ic)) {
                                    if (ic > 0.060) {
                                        exact26_hi_ic++;
                                        #pragma omp critical
                                        cout << "  [17D 26! HIT] pi=" << pi << " P=" << P << " a=" << alpha
                                             << " m=" << mode << " IC=" << fixed << setprecision(4) << ic << "\n";
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        // Special check: IMG_1531 98-char K4 with '?' = 'J' (or any of A..Z!) prepended at index 0 -> 7x14 / 14x7!
        long long j98_tested = 0, j98_hits = 0;
        vector<CribPt> cribs98 = K4_CRIBS;
        for (auto& cp : cribs98) cp.pos += 1; // shifted by +1 when ?/J is at index 0
        vector<vector<int>> perms98;
        for (int W : {2, 7, 14, 49}) {
            for (int op = 0; op < 8; ++op) perms98.push_back(make_matrix_perm(98, W, op, 98, false));
        }
        // Double 7x14 / 14x7 compositions on 98 chars
        size_t base98 = perms98.size();
        for (size_t i = 0; i < base98; ++i)
            for (size_t j = 0; j < base98; ++j)
                perms98.push_back(compose_perm(perms98[i], perms98[j]));
        for (int prep_ch = 0; prep_ch < 26; ++prep_ch) { // includes 'J'-'A' = 9!
            int k4_98[98]; k4_98[0] = prep_ch;
            for (int i = 0; i < 97; ++i) k4_98[i + 1] = K4[i];
            for (const auto& perm : perms98) {
                int un98[98];
                for (int i = 0; i < 98; ++i) un98[i] = k4_98[perm[i]];
                for (int alpha = 0; alpha < 2; ++alpha) {
                    const auto& invA = alpha ? KA_INV : AZ_INV;
                    for (int mode = 0; mode < 3; ++mode) {
                        for (int P = 1; P <= 14; ++P) {
                            j98_tested++;
                            if (check_poly_basic(un98, cribs98, invA, P, mode)) {
                                // Only count if full period <= 11 or check quadgram
                                int key[16]; fill(begin(key), end(key), -1);
                                for (auto& cp : cribs98) {
                                    int c = invA[un98[cp.pos]], p = invA[cp.pt];
                                    key[cp.pos % P] = (mode == 0) ? mod26(c - p) : (mode == 1 ? mod26(c + p) : mod26(p - c));
                                }
                                bool full = true;
                                for (int r = 0; r < P; ++r) if (key[r] == -1) full = false;
                                if (full) {
                                    const auto& encA = alpha ? KA_ENC : AZ_ENC;
                                    int dec[98];
                                    for (int i = 0; i < 98; ++i) {
                                        int c = invA[un98[i]], k = key[i % P];
                                        dec[i] = encA[(mode == 0) ? mod26(c - k) : (mode == 1 ? mod26(k - c) : mod26(c + k))];
                                    }
                                    if (qg_score(dec, 98) > -5.5) j98_hits++;
                                }
                            }
                        }
                    }
                }
            }
        }
        cout << "  Wave 17D complete: unique_97_matrix_perms=" << all_perms.size()
             << " (single+double+triple K3-style ragged & padded), poly_English_hits=" << poly_hits
             << ", autokey_survivors(>=8)=" << autokey_hits
             << ", exact26!_hiIC=" << exact26_hi_ic
             << "; IMG_1531 98-char (?->A..Z incl. J) 7x14/14x7 tested=" << j98_tested
             << ", English_hits=" << j98_hits << "\n";
    }

    // ========================================================================
    // WAVE 17E: SANBORN K2-STYLE HUMAN-ERROR RESCUE SWEEP
    //           Phase-Slip Delta in [-4..+4] Between Cribs + <=2 Crib Typos
    //           Across Periodic Poly (P=2..18), Autokey (L=1..14), & Base-10 Gromark!
    // ========================================================================
    cout << "\n=== WAVE 17E: SANBORN K2-STYLE PHASE-SLIP (Delta in [-4..+4]) & <=2 TYPO RESCUE ===\n";
    {
        // M10 Positive Control 17E: KA Vig P=8 ("ABSCISSA") with 1 letter OMITTED at pos 45
        // (shifting BERLINCLOCK phase by +1) + 1 typo inside EASTNORTHEAST!
        {
            string kw = "ABSCISSA";
            string pt = "THEQUICKBROWNFOXJUMPS" "EASTNORTHEAST" "OVERLAZYDOGANDTHENWEGOINTOTHE" "BERLINCLOCK" "ANDTHEENDOFTHISMESSAGEA";
            assert(pt.size() == 97);
            int syn[97];
            for (int i = 0; i < 97; ++i) {
                int eff_i = (i >= 45) ? (i + 1) : i; // 1 char omitted at pos 45!
                int p = KA_INV[pt[i] - 'A'];
                int k = KA_INV[kw[eff_i % 8] - 'A'];
                syn[i] = KA_ENC[mod26(p + k)];
            }
            // Inject 1 transcription typo at pos 24 ('T')!
            syn[24] = (syn[24] + 3) % 26;
            // Verify phase-slip + typo rescue recovers P=8, Delta=+1 with 23/24 matches and qg > -4.6!
            int best_match = 0; double best_qg = -99.0;
            for (int delta = -4; delta <= 4; ++delta) {
                int kcnt[8][26] = {};
                for (auto& cp : K4_CRIBS) {
                    int eff = (cp.pos >= 63) ? (cp.pos + delta) : cp.pos;
                    int r = ((eff % 8) + 8) % 8;
                    int k = mod26(KA_INV[syn[cp.pos]] - KA_INV[cp.pt]);
                    kcnt[r][k]++;
                }
                int key[8], tot = 0;
                for (int r = 0; r < 8; ++r) {
                    int bk = 0, bv = -1;
                    for (int k = 0; k < 26; ++k) if (kcnt[r][k] > bv) { bv = kcnt[r][k]; bk = k; }
                    key[r] = bk; tot += bv;
                }
                if (tot >= 22) {
                    int dec[97];
                    for (int i = 0; i < 97; ++i) {
                        int eff = (i >= 45) ? (i + delta) : i;
                        int r = ((eff % 8) + 8) % 8;
                        dec[i] = KA_ENC[mod26(KA_INV[syn[i]] - key[r])];
                    }
                    double qg = qg_score(dec, 97);
                    if (tot > best_match || (tot == best_match && qg > best_qg)) { best_match = tot; best_qg = qg; }
                }
            }
            assert(best_match == 23 && best_qg > -4.8);
            cout << "  M10 Control 17E (K2-style Omitted Char + 1 Typo, KA ABSCISSA): PASS (23/24, qg="
                 << fixed << setprecision(3) << best_qg << ")\n";
        }

        // 17E-1: Periodic AZ/KA Vig/Beau/Var for P=2..16, ALL slip positions s in [34..63] (and Delta in [-4..+4]),
        //        accepting >= 22/24 crib matches (<= 2 typos!), scoring full 97-char English quadgram!
        long long poly_tested = 0, poly_22plus = 0, poly_eng = 0;
        double best_poly_qg = -99.0; string best_poly_desc;
        for (int alpha = 0; alpha < 2; ++alpha) {
            const auto& invA = alpha ? KA_INV : AZ_INV;
            const auto& encA = alpha ? KA_ENC : AZ_ENC;
            for (int mode = 0; mode < 3; ++mode) {
                for (int P = 2; P <= 14; ++P) {
                    for (int delta = -4; delta <= 4; ++delta) {
                        poly_tested++;
                        int kcnt[16][26] = {};
                        for (auto& cp : K4_CRIBS) {
                            int eff = (cp.pos >= 63) ? (cp.pos + delta) : cp.pos;
                            int r = ((eff % P) + P) % P;
                            int c = invA[K4[cp.pos]], p = invA[cp.pt];
                            int k = (mode == 0) ? mod26(c - p) : (mode == 1 ? mod26(c + p) : mod26(p - c));
                            kcnt[r][k]++;
                        }
                        int key[16], tot = 0, covered = 0;
                        for (int r = 0; r < P; ++r) {
                            int bk = 0, bv = 0;
                            for (int k = 0; k < 26; ++k) if (kcnt[r][k] > bv) { bv = kcnt[r][k]; bk = k; }
                            key[r] = bk; tot += bv; if (bv > 0) covered++;
                        }
                        if (tot >= 22 && covered == P) {
                            poly_22plus++;
                            // Try all slip cut points between pos 34 and pos 63
                            for (int cut = 34; cut <= 63; ++cut) {
                                int dec[97];
                                for (int i = 0; i < 97; ++i) {
                                    int eff = (i >= cut) ? (i + delta) : i;
                                    int r = ((eff % P) + P) % P;
                                    int c = invA[K4[i]], k = key[r];
                                    dec[i] = encA[(mode == 0) ? mod26(c - k) : (mode == 1 ? mod26(k - c) : mod26(c + k))];
                                }
                                double qg = qg_score(dec, 97);
                                if (qg > best_poly_qg) {
                                    best_poly_qg = qg;
                                    best_poly_desc = string(alpha ? "KA" : "AZ") + " m=" + to_string(mode) +
                                        " P=" + to_string(P) + " d=" + to_string(delta) + " cut=" + to_string(cut) +
                                        " match=" + to_string(tot) + "/24 PT=" + to_str(dec, 97);
                                }
                                if (qg > -5.5) poly_eng++;
                            }
                        }
                    }
                }
            }
        }
        cout << "  17E-1 Periodic Phase-Slip+Typo (P=2..14, Delta=-4..+4, >=22/24): tested=" << poly_tested
             << ", >=22/24=" << poly_22plus << ", English(qg>-5.5)=" << poly_eng
             << ", best_qg=" << fixed << setprecision(3) << best_poly_qg << "\n";
        if (!best_poly_desc.empty()) cout << "        best: " << best_poly_desc << "\n";

        // 17E-2: Base-10 5-Digit Gromark (10^5 primers) with Phase-Slip Delta in [-2..+2] AND <=2 Typos (>=22/24)
        //        across AZ & KA x {Vig, Beau, VarBeau} + ALL 26 primer start offsets!
        long long grom_tested = 0, grom_22plus = 0, grom_eng = 0;
        double best_grom_qg = -99.0; string best_grom_desc;
        #pragma omp parallel for schedule(dynamic, 1024) reduction(+:grom_tested,grom_22plus,grom_eng)
        for (int primer = 0; primer < 100000; ++primer) {
            int g[105];
            int tmp = primer;
            for (int i = 4; i >= 0; --i) { g[i] = tmp % 10; tmp /= 10; }
            for (int i = 5; i < 105; ++i) g[i] = (g[i - 5] + g[i - 4]) % 10;

            for (int alpha = 0; alpha < 2; ++alpha) {
                const auto& invA = alpha ? KA_INV : AZ_INV;
                const auto& encA = alpha ? KA_ENC : AZ_ENC;
                for (int mode = 0; mode < 3; ++mode) {
                    // Check crib1 (pos 21..33) with g shifted by offset 0..4 (captures Delta for crib1)
                    for (int delta = -2; delta <= 2; ++delta) {
                        grom_tested++;
                        int m = 0;
                        for (auto& cp : K4_CRIBS) {
                            int gi = (cp.pos >= 63) ? (cp.pos + 2 + delta) : (cp.pos + 2);
                            int p = invA[cp.pt], c = invA[K4[cp.pos]];
                            int k = g[gi];
                            int c_exp = (mode == 0) ? mod26(p + k) : (mode == 1 ? mod26(k - p) : mod26(p - k));
                            if (c == c_exp) m++;
                        }
                        if (m >= 22) {
                            grom_22plus++;
                            int dec[97];
                            for (int i = 0; i < 97; ++i) {
                                int gi = (i >= 48) ? (i + 2 + delta) : (i + 2);
                                int c = invA[K4[i]], k = g[gi];
                                dec[i] = encA[(mode == 0) ? mod26(c - k) : (mode == 1 ? mod26(k - c) : mod26(c + k))];
                            }
                            double qg = qg_score(dec, 97);
                            if (qg > -5.5) grom_eng++;
                            #pragma omp critical
                            if (qg > best_grom_qg) {
                                best_grom_qg = qg;
                                best_grom_desc = "primer=" + to_string(primer) + " " + (alpha ? "KA" : "AZ") +
                                    " m=" + to_string(mode) + " d=" + to_string(delta) + " match=" + to_string(m) +
                                    "/24 PT=" + to_str(dec, 97);
                            }
                        }
                    }
                }
            }
        }
        cout << "  17E-2 Base-10 Gromark Phase-Slip+Typo (10^5 x 5 slips x 6 modes, >=22/24): tested=" << grom_tested
             << ", >=22/24=" << grom_22plus << ", English(qg>-5.5)=" << grom_eng << "\n";
        if (!best_grom_desc.empty()) cout << "        best: " << best_grom_desc << " qg=" << best_grom_qg << "\n";

        // 17E-3: Autokey (CTAK & PTAK, L=1..14) with <=2 Crib Typos across AZ/KA x 3 modes!
        long long ak_tested = 0, ak_hits = 0;
        int known_pt[97]; fill(begin(known_pt), end(known_pt), -1);
        for (auto& cp : K4_CRIBS) known_pt[cp.pos] = cp.pt;
        for (int alpha = 0; alpha < 2; ++alpha) {
            const auto& invA = alpha ? KA_INV : AZ_INV;
            for (int mode = 0; mode < 3; ++mode) {
                for (int is_ctak = 0; is_ctak < 2; ++is_ctak) {
                    for (int L = 1; L <= 14; ++L) {
                        ak_tested++;
                        int total = 0, matched = 0;
                        for (auto& cp : K4_CRIBS) {
                            if (cp.pos < L) continue;
                            int prev = is_ctak ? K4[cp.pos - L] : known_pt[cp.pos - L];
                            if (prev == -1) continue;
                            total++;
                            int k = invA[prev], p = invA[cp.pt];
                            int c_exp = (mode == 0) ? mod26(p + k) : (mode == 1 ? mod26(k - p) : mod26(p - k));
                            if (invA[K4[cp.pos]] == c_exp) matched++;
                        }
                        if (total >= 6 && matched >= total - 2) {
                            ak_hits++;
                            cout << "  [17E-3 AUTOKEY TYPO HIT] " << (alpha ? "KA" : "AZ")
                                 << " m=" << mode << " ctak=" << is_ctak << " L=" << L
                                 << " matched=" << matched << "/" << total << "\n";
                        }
                    }
                }
            }
        }
        cout << "  17E-3 Autokey Typo-Tolerant (L=1..14, <=2 errors, >=6 checks): tested=" << ak_tested
             << ", hits=" << ak_hits << "\n";
    }

    cout << "\n=== WAVE 17 COMPLETE ===\n";
    return 0;
}
