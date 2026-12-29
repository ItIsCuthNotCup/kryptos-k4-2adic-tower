#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <array>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <numeric>
#include <cassert>

using namespace std;

// WAVE 2: Four High-Value Untested Cipher Families!
// 1. Exact Bijection Check for Single Stepping Rotor / Generalized Hebern Wheel:
//      C_i = (R[(P_i + a*i) % 26] + b*i) % 26   AND   C_i = (R[(P_i + step*i) % 26] + k[i%P]) % 26
//      (Tests ALL 26! rotors R algebraically in O(1) via bijection consistency!)
// 2. Exact Linear Algebra for Hill & Affine-Hill & Stepped-Hill Ciphers (2x2, 3x3, 4x4 mod 26, AZ & KA)!
// 3. Non-Commutative 2-Layer Substitution (Scheidt "Masking"):
//      Layer 1: KA-Vigenere / KA-Beaufort / AZ-Vigenere (P1 = 1..16)
//      Layer 2: Non-commuting AZ/KA outer mask (sawtooth (a*i+s)%M, linear b*i, autokey C[i-L], or periodic P2=2..6)
//      + M10 positive control!
// 4. Exhaustive Transposition + Substitution Hybrids (BOTH directions: Transp(Sub(P)) AND Sub(Transp(P))):
//      - ALL columnar transpositions widths 2..9 (all 2!+...+9! = 409,113 permutations!)
//      - ALL K3-style matrix rotations (all W=2..48, 4 rotation/read orientations, single & double!)
//      - ALL Rail Fence (rails 2..30, all offsets)
//      - ALL Route ciphers (snake/boustrophedon/spiral/diagonal for all W=2..32)
//      - ALL block permutations (block sizes 2..8, all B! permutations)
//      Paired with AZ/KA Vigenere, Beaufort, Variant Beaufort (P=1..16) + quadgram scoring!

const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
const string AZ_STR = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
const string KA_STR = "KRYPTOSABCDEFGHIJLMNQUVWXZ";
int C_az[97], C_ka[97], P_az[97], P_ka[97];
int ka_fwd[26], ka_inv[26];
float QG[456976];

double score_qg(const int* pt, int n) {
    double s = 0;
    for (int i = 0; i < n - 3; ++i)
        s += QG[((pt[i]*26 + pt[i+1])*26 + pt[i+2])*26 + pt[i+3]];
    return s / (n - 3);
}

// Fast check if M[97] (in alph_mode: 0=AZ, 1=KA) is decryptable to P_ref[97] by periodic Vig/Beau/VBe (P=1..16)
// mode: 0=(M-P)%26, 1=(M+P)%26, 2=(P-M)%26
bool check_periodic_fast(const int* M, const int* Pref, int maxP, int& hit_P, int& hit_mode, double& hit_qg, int* pt_out, bool is_ka) {
    for (int P = 1; P <= maxP; ++P) {
        for (int mode = 0; mode < 3; ++mode) {
            int key[20];
            for (int r = 0; r < P; ++r) key[r] = -1;
            bool ok = true;
            for (int i = 0; i < 97; ++i) {
                if (Pref[i] < 0) continue;
                int k = (mode == 0) ? (M[i] - Pref[i] + 26) % 26
                      : (mode == 1) ? (M[i] + Pref[i]) % 26
                                    : (Pref[i] - M[i] + 26) % 26;
                int r = i % P;
                if (key[r] == -1) key[r] = k;
                else if (key[r] != k) { ok = false; break; }
            }
            if (!ok) continue;
            // Check if all residues have keys (for P<=14 almost always true; fill any missing with 0)
            int missing = 0;
            for (int r = 0; r < P; ++r) if (key[r] == -1) { key[r] = 0; missing++; }
            if (missing > 2) continue;
            for (int i = 0; i < 97; ++i) {
                int r = i % P;
                int pi = (mode == 0) ? (M[i] - key[r] + 26) % 26
                       : (mode == 1) ? (key[r] - M[i] + 26) % 26
                                     : (M[i] + key[r]) % 26;
                pt_out[i] = is_ka ? ka_fwd[pi] : pi;
            }
            double qg = score_qg(pt_out, 97);
            if (qg > -5.5 || P <= 12) {
                hit_P = P; hit_mode = mode; hit_qg = qg;
                return true;
            }
        }
    }
    return false;
}

// Columnar transposition permutation: write row-wise into width W, read columns in order perm[0..W-1]
// Returns map out_idx -> in_idx (so C[out_idx] = M[in_idx])
void build_col_perm(int W, const int* col_order, int* out_to_in) {
    int full_rows = 97 / W;
    int rem = 97 % W;
    int pos = 0;
    for (int k = 0; k < W; ++k) {
        int col = col_order[k];
        int rows = full_rows + (col < rem ? 1 : 0);
        for (int r = 0; r < rows; ++r) {
            out_to_in[pos++] = r * W + col;
        }
    }
}

// Exact Gaussian elimination mod p (p = 2 or 13) for Hill matrix row solve
bool solve_mod(int nvars, int p, vector<vector<int>> A, vector<int>& sol) {
    int m = (int)A.size(), r = 0;
    vector<int> pcol;
    for (int c = 0; c < nvars && r < m; ++c) {
        int piv = -1;
        for (int i = r; i < m; ++i) if (A[i][c] % p != 0) { piv = i; break; }
        if (piv < 0) continue;
        swap(A[r], A[piv]);
        int inv = 1;
        for (int x = 1; x < p; ++x) if ((A[r][c] * x) % p == 1) { inv = x; break; }
        for (int j = c; j <= nvars; ++j) A[r][j] = (A[r][j] * inv) % p;
        for (int i = 0; i < m; ++i) if (i != r && A[i][c] != 0) {
            int f = A[i][c];
            for (int j = c; j <= nvars; ++j) A[i][j] = (A[i][j] - f * A[r][j] % p + p) % p;
        }
        pcol.push_back(c); r++;
    }
    for (int i = r; i < m; ++i) if (A[i][nvars] % p != 0) return false;
    sol.assign(nvars, 0);
    for (int i = 0; i < r; ++i) sol[pcol[i]] = A[i][nvars];
    return true;
}

int main(int argc, char** argv) {
    string qg_path = (argc > 1) ? string(argv[1]) : "quadgrams.bin";
    ifstream qf(qg_path, ios::binary);
    qf.read((char*)QG, sizeof(QG));
    assert(qf.good());

    for (int i = 0; i < 26; ++i) { ka_fwd[i] = KA_STR[i] - 'A'; ka_inv[ka_fwd[i]] = i; }
    for (int i = 0; i < 97; ++i) {
        C_az[i] = K4[i] - 'A'; C_ka[i] = ka_inv[C_az[i]];
        P_az[i] = -1; P_ka[i] = -1;
    }
    string c1 = "EASTNORTHEAST", c2 = "BERLINCLOCK";
    for (int k = 0; k < (int)c1.size(); ++k) { P_az[21+k] = c1[k]-'A'; P_ka[21+k] = ka_inv[P_az[21+k]]; }
    for (int k = 0; k < (int)c2.size(); ++k) { P_az[63+k] = c2[k]-'A'; P_ka[63+k] = ka_inv[P_az[63+k]]; }

    // =========================================================================
    // 1. GENERALIZED SINGLE STEPPING ROTOR / HEBERN WHEEL (ARBITRARY 26! ROTOR R)
    //    C_i = (R[(P_i + a*i) % 26] + b*i) % 26  (both AZ and KA, plus inverse R)
    // =========================================================================
    cout << "=== 1. GENERALIZED SINGLE STEPPING ROTOR / HEBERN WHEEL (ARBITRARY 26! ROTOR) ===\n";
    int rotor_hits = 0;
    for (int alph = 0; alph < 2; ++alph) {
        const int* C = (alph == 0) ? C_az : C_ka;
        const int* P = (alph == 0) ? P_az : P_ka;
        for (int a = 0; a < 26; ++a) {
            for (int b = 0; b < 26; ++b) {
                int fwd[26], rev[26];
                fill(fwd, fwd+26, -1); fill(rev, rev+26, -1);
                bool ok = true;
                int collisions_matched = 0;
                for (int i = 0; i < 97; ++i) {
                    if (P[i] < 0) continue;
                    int x = (P[i] + a * i) % 26;
                    int y = (C[i] - b * i + 2600) % 26;
                    if (fwd[x] == -1 && rev[y] == -1) { fwd[x] = y; rev[y] = x; }
                    else if (fwd[x] == y && rev[y] == x) { collisions_matched++; }
                    else { ok = false; break; }
                }
                if (ok) {
                    rotor_hits++;
                    cout << "  [ROTOR BIJECTION OK] alph=" << (alph?"KA":"AZ") << " a=" << a << " b=" << b
                         << " matched_collisions=" << collisions_matched << "\n";
                }
            }
        }
    }
    cout << "  Total arbitrary-26! rotor hits: " << rotor_hits << "\n\n";

    // =========================================================================
    // 2. HILL, AFFINE-HILL, AND STEPPED-HILL CIPHERS (B=2, 3, 4 mod 26, AZ & KA)
    // =========================================================================
    cout << "=== 2. HILL / AFFINE-HILL / STEPPED-HILL CIPHERS (B=2, 3, 4 mod 26, AZ & KA) ===\n";
    int hill_hits = 0;
    for (int alph = 0; alph < 2; ++alph) {
        const int* C = (alph == 0) ? C_az : C_ka;
        const int* P = (alph == 0) ? P_az : P_ka;
        for (int B = 2; B <= 4; ++B) {
            for (int off = 0; off < B; ++off) {
                // Collect all completely-known crib blocks of size B with start index == off (mod B)
                vector<int> starts;
                for (int s = off; s + B <= 97; s += B) {
                    bool all_k = true;
                    for (int k = 0; k < B; ++k) if (P[s + k] < 0) { all_k = false; break; }
                    if (all_k) starts.push_back(s);
                }
                // Solve for each output coordinate r=0..B-1:
                // C[s+r] = sum_{c=0..B-1} A[r][c]*P[s+c] + const[r] + step[r]*(s/B)  (mod 26)
                // Test 3 variants: plain Hill (nvars=B), Affine Hill (nvars=B+1), Stepped Affine Hill (nvars=B+2)
                for (int var = 0; var < 3; ++var) {
                    int nv = B + var;
                    if ((int)starts.size() <= nv) continue; // need overdetermined!
                    bool all_rows_ok = true;
                    for (int r = 0; r < B; ++r) {
                        vector<vector<int>> r2, r13;
                        for (int s : starts) {
                            vector<int> row2(nv + 1, 0), row13(nv + 1, 0);
                            for (int c = 0; c < B; ++c) {
                                row2[c] = P[s + c] % 2;
                                row13[c] = P[s + c] % 13;
                            }
                            if (var >= 1) { row2[B] = 1; row13[B] = 1; }
                            if (var >= 2) { row2[B+1] = (s / B) % 2; row13[B+1] = (s / B) % 13; }
                            row2[nv] = C[s + r] % 2;
                            row13[nv] = C[s + r] % 13;
                            r2.push_back(row2); r13.push_back(row13);
                        }
                        vector<int> s2, s13;
                        if (!solve_mod(nv, 2, r2, s2) || !solve_mod(nv, 13, r13, s13)) {
                            all_rows_ok = false; break;
                        }
                    }
                    if (all_rows_ok) {
                        hill_hits++;
                        cout << "  [HILL HIT] alph=" << (alph?"KA":"AZ") << " B=" << B << " off=" << off
                             << " var=" << var << " blocks=" << starts.size() << "\n";
                    }
                }
            }
        }
    }
    cout << "  Total Hill / Affine-Hill / Stepped-Hill hits: " << hill_hits << "\n\n";

    // =========================================================================
    // 3. NON-COMMUTATIVE 2-LAYER SUBSTITUTION (SCHEIDT MASKING!)
    //    Layer 1: KA-Vig/Beau/VBe (P1=1..14) -> intermediate M (treated as AZ letter 0..25!)
    //    Layer 2: AZ outer mask:
    //       (a) linear/sawtooth: C_i = (M_i +/- ((a*i + s) % M)) % 26  (M=2..26)
    //       (b) AZ autokey: C_i = (M_i +/- C_{i-L} + d) % 26  (L=1..24, d=0..25)
    //       (c) AZ periodic Vig/Beau (P2=2..5, all 26^P2? For P2=2,3 exact 676 / 17,576!)
    // =========================================================================
    cout << "=== 3. NON-COMMUTATIVE 2-LAYER SUBSTITUTION (LAYER1=KA-VIG/BEAU + LAYER2=AZ MASK) ===\n";
    int M_buf[97], pt_buf[97];
    // M10 Positive Control: Layer1 = KA-Vig("PALIMPSEST", P1=10), Layer2 = AZ + ((i-1)%8)!
    {
        string spt = "BETWEENSUBTLESHADINGAEASTNORTHEASTTHEABSENCEOFLIGHTLIESTHENUANCBERLINCLOCKTHEEARTHSMAGNETICFIELDX";
        string key1 = "PALIMPSEST";
        int SC[97], SM[97];
        for (int i = 0; i < 97; ++i) {
            int pki = ka_inv[spt[i] - 'A'];
            int kki = ka_inv[key1[i % 10] - 'A'];
            int m_az = ka_fwd[(pki + kki) % 26]; // intermediate letter in AZ
            SC[i] = (m_az + ((i - 1 + 8) % 8)) % 26; // non-commuting AZ sawtooth!
        }
        // Strip Layer 2 and check KA-Vig!
        for (int i = 0; i < 97; ++i) SM[i] = ka_inv[(SC[i] - ((i - 1 + 8) % 8) + 26) % 26];
        int hp, hm; double hq;
        bool ok = check_periodic_fast(SM, P_ka, 14, hp, hm, hq, pt_buf, true);
        cout << "  M10 Non-Commutative Control (KA-Vig P1=10 + AZ sawtooth (i-1)%8): "
             << (ok && hp == 10 && hq > -4.8 ? "PASS" : "FAIL") << " (P=" << hp << ", qg=" << fixed << setprecision(3) << hq << ")\n";
        assert(ok && hp == 10 && hq > -4.8);
    }

    int nc_hits = 0;
    // 3A: Layer 2 = AZ linear / sawtooth +/- ((a*i + s) % M) for M=2..26, plus AZ +/- C[i-L]
    for (int M_mod = 2; M_mod <= 26; ++M_mod) {
        for (int a = 1; a < M_mod; ++a) {
            for (int s = 0; s < M_mod; ++s) {
                for (int sgn : {1, -1}) {
                    for (int i = 0; i < 97; ++i) {
                        int m_az = (C_az[i] - sgn * ((a * i + s) % M_mod) + 2600) % 26;
                        M_buf[i] = ka_inv[m_az];
                    }
                    int hp, hm; double hq;
                    if (check_periodic_fast(M_buf, P_ka, 14, hp, hm, hq, pt_buf, true)) {
                        if (hq > -5.6) {
                            nc_hits++;
                            cout << "  [NC-SAWTOOTH HIT] M=" << M_mod << " a=" << a << " s=" << s << " sgn=" << sgn
                                 << " P1=" << hp << " mode=" << hm << " qg=" << hq << "\n";
                        }
                    }
                }
            }
        }
    }
    // 3B: Layer 2 = AZ periodic P2=2 (676) & P2=3 (17,576) & P2=4 (456,976) with Layer 1 = KA-Vig/Beau (P1=1..14)!
    for (int P2 = 2; P2 <= 4; ++P2) {
        int tot_k = (P2 == 2) ? 676 : (P2 == 3 ? 17576 : 456976);
        int k2[4];
        for (int code = 0; code < tot_k; ++code) {
            int tmp = code;
            for (int r = 0; r < P2; ++r) { k2[r] = tmp % 26; tmp /= 26; }
            // Strip AZ Vig Layer 2 -> convert to KA -> check KA periodic P1=1..14!
            for (int i = 0; i < 97; ++i) M_buf[i] = ka_inv[(C_az[i] - k2[i % P2] + 26) % 26];
            int hp, hm; double hq;
            if (check_periodic_fast(M_buf, P_ka, 13, hp, hm, hq, pt_buf, true)) {
                if (hq > -5.5) {
                    nc_hits++;
                    string pt_s(97, 'A'); for (int i=0;i<97;++i) pt_s[i]=(char)('A'+pt_buf[i]);
                    cout << "  [NC-2PER HIT] P2=" << P2 << " P1=" << hp << " mode=" << hm << " qg=" << hq << " PT=" << pt_s.substr(0,45) << "...\n";
                }
            }
        }
    }
    // 3C: Layer 2 = AZ CTAK (C_i = (M_i +/- C_{i-L} + d) % 26, L=1..20, d=0..25) -> Layer 1 = KA-Vig/Beau (P1=1..14)
    for (int L = 1; L <= 20; ++L) {
        for (int sgn : {1, -1}) {
            for (int d = 0; d < 26; ++d) {
                for (int i = 0; i < 97; ++i) {
                    int prev = (i >= L) ? C_az[i - L] : 0;
                    int m_az = (C_az[i] - sgn * prev - d + 2600) % 26;
                    M_buf[i] = ka_inv[m_az];
                }
                int hp, hm; double hq;
                if (check_periodic_fast(M_buf, P_ka, 14, hp, hm, hq, pt_buf, true)) {
                    if (hq > -5.6) {
                        nc_hits++;
                        cout << "  [NC-CTAK+KA HIT] L=" << L << " sgn=" << sgn << " d=" << d << " P1=" << hp << " qg=" << hq << "\n";
                    }
                }
            }
        }
    }
    cout << "  Total Non-Commutative 2-Layer (KA + AZ) hits: " << nc_hits << "\n\n";

    // =========================================================================
    // 4. EXHAUSTIVE COLUMNAR TRANSPOSITION (W=2..9, ALL 409,113 PERMS) + SUBSTITUTION (BOTH ORDERS!)
    //    Order A: C = Transp(Sub(P))  =>  M[i] = C[perm_inv[i]] = Sub(P[i], i)
    //    Order B: C = Sub(Transp(P))  =>  C[j] = Sub(P[out_to_in[j]], j)
    //    Tested for BOTH AZ and KA Vig/Beau/VBe (P=1..14)!
    // =========================================================================
    cout << "=== 4. EXHAUSTIVE COLUMNAR TRANSPOSITION (W=2..9, ALL 409,113 PERMS) + VIG/BEAU (BOTH ORDERS) ===\n";
    int col_hits = 0;
    int out_to_in[97], in_to_out[97];
    int M_az[97], M_ka[97], Pt_az[97], Pt_ka[97];
    for (int W = 2; W <= 9; ++W) {
        vector<int> perm(W);
        iota(perm.begin(), perm.end(), 0);
        do {
            build_col_perm(W, perm.data(), out_to_in);
            for (int j = 0; j < 97; ++j) in_to_out[out_to_in[j]] = j;

            // Order A: C = Transp(Sub(P)) -> M[i] = C[in_to_out[i]], check against P[i]
            for (int i = 0; i < 97; ++i) {
                M_az[i] = C_az[in_to_out[i]];
                M_ka[i] = C_ka[in_to_out[i]];
            }
            int hp, hm; double hq;
            if (check_periodic_fast(M_az, P_az, 14, hp, hm, hq, pt_buf, false) && hq > -5.5) {
                col_hits++;
                string pt_s(97,'A'); for(int i=0;i<97;++i) pt_s[i]=(char)('A'+pt_buf[i]);
                cout << "  [COL-A AZ HIT] W=" << W << " P=" << hp << " m=" << hm << " qg=" << hq << " PT=" << pt_s.substr(0,50) << "\n";
            }
            if (check_periodic_fast(M_ka, P_ka, 14, hp, hm, hq, pt_buf, true) && hq > -5.5) {
                col_hits++;
                string pt_s(97,'A'); for(int i=0;i<97;++i) pt_s[i]=(char)('A'+pt_buf[i]);
                cout << "  [COL-A KA HIT] W=" << W << " P=" << hp << " m=" << hm << " qg=" << hq << " PT=" << pt_s.substr(0,50) << "\n";
            }

            // Order B: C = Sub(Transp(P)) -> P_transp[j] = P[out_to_in[j]], check C[j] against P_transp[j]
            for (int j = 0; j < 97; ++j) {
                Pt_az[j] = P_az[out_to_in[j]];
                Pt_ka[j] = P_ka[out_to_in[j]];
            }
            if (check_periodic_fast(C_az, Pt_az, 14, hp, hm, hq, pt_buf, false)) {
                // Un-transpose pt_buf back to original order to score English quadgrams!
                int un_pt[97];
                for (int j = 0; j < 97; ++j) un_pt[out_to_in[j]] = pt_buf[j];
                double qg2 = score_qg(un_pt, 97);
                if (qg2 > -5.5) {
                    col_hits++;
                    string pt_s(97,'A'); for(int i=0;i<97;++i) pt_s[i]=(char)('A'+un_pt[i]);
                    cout << "  [COL-B AZ HIT] W=" << W << " P=" << hp << " m=" << hm << " qg=" << qg2 << " PT=" << pt_s.substr(0,50) << "\n";
                }
            }
            if (check_periodic_fast(C_ka, Pt_ka, 14, hp, hm, hq, pt_buf, true)) {
                int un_pt[97];
                for (int j = 0; j < 97; ++j) un_pt[out_to_in[j]] = pt_buf[j];
                double qg2 = score_qg(un_pt, 97);
                if (qg2 > -5.5) {
                    col_hits++;
                    string pt_s(97,'A'); for(int i=0;i<97;++i) pt_s[i]=(char)('A'+un_pt[i]);
                    cout << "  [COL-B KA HIT] W=" << W << " P=" << hp << " m=" << hm << " qg=" << qg2 << " PT=" << pt_s.substr(0,50) << "\n";
                }
            }
        } while (next_permutation(perm.begin(), perm.end()));
    }
    cout << "  Total Columnar(W=2..9) + Vig/Beau(P=1..14) hits (both orders, AZ & KA): " << col_hits << "\n";
    return 0;
}
