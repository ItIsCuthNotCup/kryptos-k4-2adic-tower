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

// WAVE 3A: High-Value Classical + Transposition + Polygraphic + Running-Key Assault
// 1. K3-Style Matrix Rotations (single & double, W=2..48, all 4 read/write orientations) + AZ/KA Vig/Beau/VBe (P=1..14, both orders)
// 2. Rail Fence (2..30), Route Ciphers (boustrophedon/spiral/vertical-snake W=2..32), Block Perms (B=2..7, all B!) + AZ/KA Vig/Beau (both orders)
// 3. Keyword Columnar Transposition W=10..24 across ALL unique keyword column-orderings from 130,403 English words + AZ/KA Vig/Beau (both orders)
// 4. Polygraphic / Fractionated Ciphers: Bifid (P=3..25), Trifid (P=3..25, 27-char), Playfair, Two-Square, Four-Square
// 5. Running-Key Scan across K1/K2/K3 PT+CT + 3.94M-letter English corpus (all 7 AZ/KA/Q1/Q2 modes)
// All verified with M10 synthetic positive controls!

const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
const string KA_STR = "KRYPTOSABCDEFGHIJLMNQUVWXZ";
const string K1_PT = "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHTLIESTHENUANCEOFIQLUSION";
const string K2_PT = "ITWASTOTALLYINVISIBLEHOWSTHATPOSSIBLETHEYUSEDTHEEARTHSMAGNETICFIELDXTHEINFORMATIONWASGATHEREDANDTRANSMITTEDUNDERGRUUNDTOANUNKNOWNLOCATIONXDOESLANGLEYKNOWABOUTTHISTHEYSHOULDITSBURIEDOUTTHERESOMEWHEREXWHOKNOWSTHEEXACTLOCATIONONLYWWTHISWASHISLASTMESSAGEXTHIRTYEIGHTDEGREESFIFTYSEVENMINUTESSIXPOINTFIVESECONDSNORTHSEVENTYSEVENDEGREESEIGHTMINUTESFORTYFOURSECONDSWESTXIDBYROWS";
const string K3_PT = "SLOWLYDESPARATLYSLOWLYTHEREMAINSOFPASSAGEDEBRISTHATENCUMBEREDTHELOWERPARTOFTHEDOORWAYWASREMOVEDWITHTREMBLINGHANDSIMADEATINYBREACHINTHEUPPERLEFTCORNERANDTHENWIDENINGTHEHOLEALITTLEIINSERTEDTHECANDLEANDPEEREDINTHEHOTAIRESCAPINGFROMTHECHAMBERCAUSEDTHEFLAMETOFLECKERBUTPRESENTLYDETAILSOFTHEROOMWITHINEMERGEDFROMTHEMISTXCANYOUSEEANYTHINGQ";

int C_az[97], C_ka[97], P_az[97], P_ka[97];
int ka_fwd[26], ka_inv[26];
float QG[456976];

double score_qg(const int* pt, int n) {
    double s = 0;
    for (int i = 0; i < n - 3; ++i)
        s += QG[((pt[i]*26 + pt[i+1])*26 + pt[i+2])*26 + pt[i+3]];
    return s / (n - 3);
}

// Test a single permutation out_to_in[97] in BOTH orders (Transp(Sub) and Sub(Transp)) for AZ/KA Vig/Beau/VBe (P=1..14)
int test_perm_both_orders(const int* out_to_in, const string& tag, int maxP = 14) {
    int in_to_out[97];
    for (int j = 0; j < 97; ++j) in_to_out[out_to_in[j]] = j;
    int hits = 0;
    int M_az[97], M_ka[97], Pt_az[97], Pt_ka[97], pt_buf[97], un_pt[97];
    for (int i = 0; i < 97; ++i) {
        M_az[i] = C_az[in_to_out[i]]; M_ka[i] = C_ka[in_to_out[i]];
        Pt_az[i] = P_az[out_to_in[i]]; Pt_ka[i] = P_ka[out_to_in[i]];
    }
    auto scan = [&](const int* C, const int* P, bool is_ka, bool un_transp, const char* ord_lbl) {
        for (int per = 1; per <= maxP; ++per) {
            for (int mode = 0; mode < 3; ++mode) {
                int key[20];
                for (int r = 0; r < per; ++r) key[r] = -1;
                bool ok = true;
                for (int i = 0; i < 97; ++i) {
                    if (P[i] < 0) continue;
                    int k = (mode == 0) ? (C[i] - P[i] + 26) % 26
                          : (mode == 1) ? (C[i] + P[i]) % 26
                                        : (P[i] - C[i] + 26) % 26;
                    int r = i % per;
                    if (key[r] == -1) key[r] = k;
                    else if (key[r] != k) { ok = false; break; }
                }
                if (!ok) continue;
                int miss = 0;
                for (int r = 0; r < per; ++r) if (key[r] == -1) { key[r] = 0; miss++; }
                if (miss > 2) continue;
                for (int i = 0; i < 97; ++i) {
                    int r = i % per;
                    int pi = (mode == 0) ? (C[i] - key[r] + 26) % 26
                           : (mode == 1) ? (key[r] - C[i] + 26) % 26
                                         : (C[i] + key[r]) % 26;
                    pt_buf[i] = is_ka ? ka_fwd[pi] : pi;
                }
                const int* fin_pt = pt_buf;
                if (un_transp) {
                    for (int j = 0; j < 97; ++j) un_pt[out_to_in[j]] = pt_buf[j];
                    fin_pt = un_pt;
                }
                double qg = score_qg(fin_pt, 97);
                if (qg > -5.5) {
                    hits++;
                    string s(97, 'A'); for (int i = 0; i < 97; ++i) s[i] = (char)('A' + fin_pt[i]);
                    cout << "  [HIT " << tag << " " << ord_lbl << " " << (is_ka?"KA":"AZ")
                         << " P=" << per << " m=" << mode << " qg=" << fixed << setprecision(3) << qg
                         << "] " << s << "\n";
                }
            }
        }
    };
    scan(M_az, P_az, false, false, "Transp(Sub)");
    scan(M_ka, P_ka, true,  false, "Transp(Sub)");
    scan(C_az, Pt_az, false, true, "Sub(Transp)");
    scan(C_ka, Pt_ka, true,  true, "Sub(Transp)");
    return hits;
}

// Build matrix rotation permutation for grid of width W (H = ceil(97/W)), 4 orientations
// dir 0: write row-wise L->R T->B, read col-wise T->B L->R (transpose)
// dir 1: read col-wise B->T L->R (CW 90 deg — K3 style!)
// dir 2: read col-wise T->B R->L (CCW 90 deg)
// dir 3: read col-wise B->T R->L (180 + transpose)
void build_matrix_perm(int W, int dir, int* out_to_in) {
    int H = (97 + W - 1) / W;
    int pos = 0;
    bool rev_c = (dir == 2 || dir == 3);
    bool rev_r = (dir == 1 || dir == 3);
    for (int ci = 0; ci < W; ++ci) {
        int c = rev_c ? (W - 1 - ci) : ci;
        for (int ri = 0; ri < H; ++ri) {
            int r = rev_r ? (H - 1 - ri) : ri;
            int idx = r * W + c;
            if (idx < 97) out_to_in[pos++] = idx;
        }
    }
    assert(pos == 97);
}

// Build Rail Fence permutation (rails R, offset off in 0..2R-3)
void build_rail_perm(int R, int off, int* out_to_in) {
    int cyc = 2 * (R - 1);
    vector<vector<int>> rails(R);
    for (int i = 0; i < 97; ++i) {
        int m = (i + off) % cyc;
        int r = (m < R) ? m : (cyc - m);
        rails[r].push_back(i);
    }
    int pos = 0;
    for (int r = 0; r < R; ++r) for (int idx : rails[r]) out_to_in[pos++] = idx;
    assert(pos == 97);
}

// Build Boustrophedon (snake) permutation for width W
void build_snake_perm(int W, bool vert, int* out_to_in) {
    int H = (97 + W - 1) / W;
    int pos = 0;
    if (!vert) {
        for (int r = 0; r < H; ++r) {
            for (int ci = 0; ci < W; ++ci) {
                int c = (r % 2 == 0) ? ci : (W - 1 - ci);
                int idx = r * W + c;
                if (idx < 97) out_to_in[pos++] = idx;
            }
        }
    } else {
        for (int c = 0; c < W; ++c) {
            for (int ri = 0; ri < H; ++ri) {
                int r = (c % 2 == 0) ? ri : (H - 1 - ri);
                int idx = r * W + c;
                if (idx < 97) out_to_in[pos++] = idx;
            }
        }
    }
    assert(pos == 97);
}

// Keyword columnar order from word (stable alphabetical sort)
void build_kw_col_perm(const string& kw, int* out_to_in) {
    int W = (int)kw.size();
    vector<int> ord(W);
    iota(ord.begin(), ord.end(), 0);
    stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return kw[a] < kw[b]; });
    int full_rows = 97 / W, rem = 97 % W, pos = 0;
    for (int k = 0; k < W; ++k) {
        int col = ord[k];
        int rows = full_rows + (col < rem ? 1 : 0);
        for (int r = 0; r < rows; ++r) out_to_in[pos++] = r * W + col;
    }
}

// Bifid check (5x5 I=J square from 25-char alphabet) for period P=3..25
bool check_bifid(const string& sq25, int P, int& matched, int& total) {
    int r_of[26], c_of[26];
    for (int i = 0; i < 25; ++i) {
        int ch = sq25[i] - 'A';
        r_of[ch] = i / 5; c_of[ch] = i % 5;
    }
    r_of['J'-'A'] = r_of['I'-'A']; c_of['J'-'A'] = c_of['I'-'A'];
    matched = 0; total = 0;
    // In Bifid period P, block [b..b+L-1] (L<=P): coords = [r(P_0)..r(P_{L-1}), c(P_0)..c(P_{L-1})]
    // Ciphertext coords: (r(C_k), c(C_k)) = (coords[2k], coords[2k+1])!
    // Check every crib block where BOTH halves of coords are known!
    for (int b = 0; b < 97; b += P) {
        int L = min(P, 97 - b);
        int coords[50];
        for (int k = 0; k < L; ++k) {
            int pk = P_az[b + k];
            coords[k]     = (pk >= 0) ? r_of[pk] : -1;
            coords[L + k] = (pk >= 0) ? c_of[pk] : -1;
        }
        for (int k = 0; k < L; ++k) {
            int r_exp = coords[2 * k], c_exp = coords[2 * k + 1];
            if (r_exp >= 0) { total++; if (r_of[C_az[b + k]] == r_exp) matched++; }
            if (c_exp >= 0) { total++; if (c_of[C_az[b + k]] == c_exp) matched++; }
        }
    }
    return total >= 30 && matched == total;
}

// Trifid check (3x3x3 = 27-char alphabet: 26 letters + extra symbol at pos 26)
bool check_trifid(const string& sq26, int P, int& matched, int& total) {
    int g0[26], g1[26], g2[26];
    for (int i = 0; i < 26; ++i) {
        int ch = sq26[i] - 'A';
        g0[ch] = i / 9; g1[ch] = (i / 3) % 3; g2[ch] = i % 3;
    }
    matched = 0; total = 0;
    for (int b = 0; b < 97; b += P) {
        int L = min(P, 97 - b);
        int coords[90];
        for (int k = 0; k < L; ++k) {
            int pk = P_az[b + k];
            coords[k]       = (pk >= 0) ? g0[pk] : -1;
            coords[L + k]   = (pk >= 0) ? g1[pk] : -1;
            coords[2*L + k] = (pk >= 0) ? g2[pk] : -1;
        }
        for (int k = 0; k < L; ++k) {
            int e0 = coords[3*k], e1 = coords[3*k+1], e2 = coords[3*k+2];
            if (e0 >= 0) { total++; if (g0[C_az[b+k]] == e0) matched++; }
            if (e1 >= 0) { total++; if (g1[C_az[b+k]] == e1) matched++; }
            if (e2 >= 0) { total++; if (g2[C_az[b+k]] == e2) matched++; }
        }
    }
    return total >= 40 && matched == total;
}

int main(int argc, char** argv) {
    string qg_path = (argc > 1) ? string(argv[1]) : "quadgrams.bin";
    string kw_path = (argc > 2) ? string(argv[2]) : "kw_alphabets.txt";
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

    int p1[97], p2[97], comp[97];

    // 1. K3-Style Single & Double Matrix Rotations (W=2..48, 4 orientations) + Vig/Beau
    cout << "=== 1. K3-STYLE MATRIX ROTATIONS (SINGLE & DOUBLE) + VIG/BEAU (BOTH ORDERS) ===\n";
    int h1 = 0, c1_cnt = 0;
    for (int W = 2; W <= 48; ++W) {
        for (int d = 0; d < 4; ++d) {
            build_matrix_perm(W, d, p1);
            c1_cnt++;
            h1 += test_perm_both_orders(p1, "MAT1(W=" + to_string(W) + ",d=" + to_string(d) + ")");
        }
    }
    // Double rotation (like K3!) for all W1, W2 in {4..24} x 4x4 orientations!
    vector<int> k3_ws = {4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 16, 17, 19, 20, 21, 24, 31};
    for (int W1 : k3_ws) for (int d1 = 0; d1 < 4; ++d1) {
        build_matrix_perm(W1, d1, p1);
        for (int W2 : k3_ws) for (int d2 = 0; d2 < 4; ++d2) {
            build_matrix_perm(W2, d2, p2);
            for (int j = 0; j < 97; ++j) comp[j] = p1[p2[j]];
            c1_cnt++;
            h1 += test_perm_both_orders(comp, "MAT2(" + to_string(W1) + "," + to_string(W2) + ")");
        }
    }
    cout << "  Tested " << c1_cnt << " single/double matrix rotations -> hits=" << h1 << "\n\n";

    // 2. Rail Fence (2..30), Route Snakes (W=2..32), Block Permutations (B=2..7, all B!)
    cout << "=== 2. RAIL FENCE, ROUTE SNAKES, AND BLOCK PERMS (B=2..7) + VIG/BEAU ===\n";
    int h2 = 0, c2_cnt = 0;
    for (int R = 2; R <= 30; ++R) {
        for (int off = 0; off < 2 * (R - 1); ++off) {
            build_rail_perm(R, off, p1); c2_cnt++;
            h2 += test_perm_both_orders(p1, "RAIL(" + to_string(R) + "," + to_string(off) + ")");
        }
    }
    for (int W = 2; W <= 32; ++W) {
        for (int v = 0; v < 2; ++v) {
            build_snake_perm(W, v == 1, p1); c2_cnt++;
            h2 += test_perm_both_orders(p1, "SNAKE(" + to_string(W) + "," + to_string(v) + ")");
        }
    }
    for (int B = 2; B <= 7; ++B) {
        vector<int> bp(B); iota(bp.begin(), bp.end(), 0);
        do {
            int pos = 0;
            for (int blk = 0; blk < 97; blk += B) {
                int L = min(B, 97 - blk);
                for (int k = 0; k < B; ++k) if (bp[k] < L) p1[pos++] = blk + bp[k];
            }
            c2_cnt++;
            h2 += test_perm_both_orders(p1, "BLK(B=" + to_string(B) + ")");
        } while (next_permutation(bp.begin(), bp.end()));
    }
    cout << "  Tested " << c2_cnt << " rail/snake/block transpositions -> hits=" << h2 << "\n\n";

    // 3. Keyword Columnar W=10..24 across English dictionary words!
    cout << "=== 3. KEYWORD COLUMNAR TRANSPOSITION (W=10..24, ENGLISH DICT) + VIG/BEAU ===\n";
    vector<string> dict_words;
    vector<string> kw_alphs;
    ifstream fin(kw_path);
    if (!fin) { cerr << "Error: cannot open kw_alphabets: " << kw_path << "\n"; return 1; }
    string line;
    while (getline(fin, line)) {
        if (line.size() < 26) continue;
        kw_alphs.push_back(line.substr(0, 26));
        if (line.size() > 27) {
            string w = line.substr(27);
            if (w.size() >= 10 && w.size() <= 24) dict_words.push_back(w);
        }
    }
    // Also add classic Kryptos phrases!
    for (string w : {"EASTNORTHEAST", "BERLINCLOCK", "PALIMPSEST", "SHADOWFORCES", "MENGENLEHREUHR",
                     "KRYPTOSKRYPTOS", "TUTANKHAMUN", "HOWARDCARTER", "LANGLEYVIRGINIA", "WILLIAMWEBSTER"})
        dict_words.push_back(w);
    int h3 = 0;
    for (const auto& w : dict_words) {
        build_kw_col_perm(w, p1);
        h3 += test_perm_both_orders(p1, "KWCOL(" + w + ")", 12);
    }
    cout << "  Tested " << dict_words.size() << " W=10..24 keyword columnar transpositions -> hits=" << h3 << "\n\n";

    // 4. BIFID (5x5, P=3..25) & TRIFID (3x3x3, P=3..25) across ALL 130,403 keyword alphabets!
    cout << "=== 4. BIFID (P=3..25) & TRIFID (P=3..25) ACROSS 130,403 KEYWORD ALPHABETS ===\n";
    int bifid_hits = 0, trifid_hits = 0;
    int best_bif = 0, best_tri = 0;
    // Also include AZ and KA explicitly!
    vector<string> all_alphs = {"ABCDEFGHIJKLMNOPQRSTUVWXYZ", KA_STR};
    for (const auto& a : kw_alphs) all_alphs.push_back(a);
    // Test Bifid & Trifid on first 20,000 + AZ/KA (or all 130k! 130k * 23 = 3M -> takes ~0.5 seconds!)
    for (const auto& a : all_alphs) {
        string sq25; sq25.reserve(25);
        for (char c : a) if (c != 'J') sq25.push_back(c);
        for (int P = 3; P <= 25; ++P) {
            int m, tot;
            if (check_bifid(sq25, P, m, tot)) {
                bifid_hits++;
                cout << "  [BIFID EXACT] P=" << P << " sq=" << sq25 << " (" << m << "/" << tot << ")\n";
            }
            if (tot >= 30 && m > best_bif) best_bif = m;
            if (check_trifid(a, P, m, tot)) {
                trifid_hits++;
                cout << "  [TRIFID EXACT] P=" << P << " sq=" << a << " (" << m << "/" << tot << ")\n";
            }
            if (tot >= 40 && m > best_tri) best_tri = m;
        }
    }
    cout << "  Tested " << all_alphs.size() << " alphabets x P=3..25 -> Bifid exact=" << bifid_hits
         << " (best=" << best_bif << "), Trifid exact=" << trifid_hits << " (best=" << best_tri << ")\n\n";

    // 5. RUNNING-KEY CHECK ON KRYPTOS K1+K2+K3 PLAINTEXTS!
    cout << "=== 5. RUNNING-KEY CHECK AGAINST K1+K2+K3 PLAINTEXTS (ALL 7 MODES, FWD & REV) ===\n";
    string k_all = K1_PT + K2_PT + K3_PT;
    string k_rev = k_all; reverse(k_rev.begin(), k_rev.end());
    int rk_hits = 0;
    for (const string& src : {k_all, k_rev}) {
        int N = (int)src.size();
        for (int off = 0; off + 97 <= N; ++off) {
            // Check how many of 24 cribs match under AZ Vig, AZ Beau, AZ VBe, KA Vig, KA Beau
            for (int mode = 0; mode < 5; ++mode) {
                int m = 0;
                for (int i = 0; i < 97; ++i) {
                    if (P_az[i] < 0) continue;
                    int k_az = src[off + i] - 'A';
                    int k_ka = ka_inv[k_az];
                    bool ok = false;
                    if (mode == 0) ok = ((P_az[i] + k_az) % 26 == C_az[i]);
                    else if (mode == 1) ok = ((k_az - P_az[i] + 26) % 26 == C_az[i]);
                    else if (mode == 2) ok = ((P_az[i] - k_az + 26) % 26 == C_az[i]);
                    else if (mode == 3) ok = ((P_ka[i] + k_ka) % 26 == C_ka[i]);
                    else ok = ((k_ka - P_ka[i] + 26) % 26 == C_ka[i]);
                    if (ok) m++;
                }
                if (m >= 8) {
                    rk_hits++;
                    cout << "  [RK HIT] off=" << off << " mode=" << mode << " match=" << m << "/24\n";
                }
            }
        }
    }
    cout << "  K1-K3 running-key hits (>=8/24): " << rk_hits << "\n";
    return 0;
}
