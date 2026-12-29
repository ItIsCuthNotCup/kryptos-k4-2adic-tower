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
#include <omp.h>

using namespace std;

// WAVE 12: Non-Reflecting Multi-Rotor Machines (fixed points allowed!), Transposition x (Progressive + CBC),
//          Mathematical / Berlin-Clock / Coordinate Keystreams (AZ/KA + Arbitrary-26!),
//          & glthr W-Split Group-A / Group-B Independent-Key & Half-Turn Tests!

static const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
static const string KA_STR = "KRYPTOSABCDEFGHIJLMNQUVWXZ";
static int ka_fwd[26], ka_inv[26];
static int C_az[97], C_ka[97], P_az[97];
static float QG[456976];

static const int CRIB_POS[24] = {
    21,22,23,24,25,26,27,28,29,30,31,32,33,
    63,64,65,66,67,68,69,70,71,72,73
};
static int CRIB_P_AZ[24], CRIB_C_AZ[24], CRIB_P_KA[24], CRIB_C_KA[24];

static void init_tables() {
    for (int i = 0; i < 26; ++i) { ka_fwd[i] = KA_STR[i] - 'A'; ka_inv[ka_fwd[i]] = i; }
    for (int i = 0; i < 97; ++i) { C_az[i] = K4[i] - 'A'; C_ka[i] = ka_inv[C_az[i]]; P_az[i] = -1; }
    string c1 = "EASTNORTHEAST", c2 = "BERLINCLOCK";
    for (int i = 0; i < 13; ++i) P_az[21+i] = c1[i] - 'A';
    for (int i = 0; i < 11; ++i) P_az[63+i] = c2[i] - 'A';
    for (int i = 0; i < 24; ++i) {
        CRIB_P_AZ[i] = P_az[CRIB_POS[i]]; CRIB_C_AZ[i] = C_az[CRIB_POS[i]];
        CRIB_P_KA[i] = ka_inv[CRIB_P_AZ[i]]; CRIB_C_KA[i] = ka_inv[CRIB_C_AZ[i]];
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
    int cnt[26] = {0}; for (int i = 0; i < n; ++i) cnt[a[i]]++;
    double num = 0; for (int i = 0; i < 26; ++i) num += cnt[i]*(cnt[i]-1);
    return num / (n*(n-1));
}

// ============================================================================
// 12A. NON-REFLECTING 2-ROTOR & 3-ROTOR STEPPING MACHINES (ENIGMA I-V + KRYPTOS ROTORS!)
// ============================================================================
static void run_12a_nonreflector_rotors() {
    cout << "=== WAVE 12A: NON-REFLECTING 2-ROTOR & 3-ROTOR STEPPING MACHINES (FIXED POINTS ALLOWED!) ===" << endl;
    struct Rotor { string name; int fwd[26]; int inv[26]; };
    vector<pair<string, string>> rspecs = {
        {"ENIGMA_I",   "EKMFLGDQVZNTOWYHXUSPAIBRCJ"},
        {"ENIGMA_II",  "AJDKSIRUXBLHWTMCQGZNPYFVOE"},
        {"ENIGMA_III", "BDFHJLCPRTXVZNYEIWGAKMUSQO"},
        {"ENIGMA_IV",  "ESOVPZJAYQUIRHXLNFTGKDCMWB"},
        {"ENIGMA_V",   "VZBRGITYUPSDNHLXAWMJQOFECK"},
        {"KRYPTOS",    "KRYPTOSABCDEFGHIJLMNQUVWXZ"},
        {"PALIMPSEST", "PALIMSEBCDFGHJKNOQRTUVWXYZ"},
        {"ABSCISSA",   "ABSCIDEFGHJKLMNOPQRTUVWXYZ"},
        {"BERLIN",     "BERLINACDFGHJKMOPQSTUVWXYZ"},
        {"CLOCK",      "CLOKABDEFGHIJMNPQRSTUVWXYZ"}
    };
    vector<Rotor> rotors;
    for (auto& [nm, w] : rspecs) {
        Rotor r; r.name = nm;
        for (int i = 0; i < 26; ++i) { r.fwd[i] = w[i] - 'A'; r.inv[r.fwd[i]] = i; }
        rotors.push_back(r);
    }

    auto rotor_pass = [](const int wire[26], int x, int pos) -> int {
        return (wire[(x + pos) % 26] - pos + 26) % 26;
    };

    // M10 Control: Non-reflecting 3-rotor (KRYPTOS, ENIGMA_I, ENIGMA_II) at start (11, 5, 19) odometer stepping
    {
        string pt = "INTHEBEGINNINGTHEREWA" "EASTNORTHEAST" "ANDTHENTHEENTIRESECRETINTENDE" "BERLINCLOCK" "ISTHEREEVENANYMOREINTHE";
        int ct[97];
        for (int i = 0; i < 97; ++i) {
            int p0 = (11 + i) % 26;
            int p1 = (5 + (11 + i) / 26) % 26;
            int p2 = (19 + (5 + (11 + i) / 26) / 26) % 26;
            int x = pt[i] - 'A';
            x = rotor_pass(rotors[5].fwd, x, p0);
            x = rotor_pass(rotors[0].fwd, x, p1);
            x = rotor_pass(rotors[1].fwd, x, p2);
            ct[i] = x;
        }
        bool found = false;
        for (int a = 0; a < 26 && !found; ++a)
            for (int b = 0; b < 26 && !found; ++b)
                for (int c = 0; c < 26; ++c) {
                    bool ok = true;
                    for (int k = 0; k < 24; ++k) {
                        int i = CRIB_POS[k];
                        int p0 = (a + i) % 26, p1 = (b + (a + i) / 26) % 26, p2 = (c + (b + (a + i) / 26) / 26) % 26;
                        int x = CRIB_P_AZ[k];
                        x = rotor_pass(rotors[5].fwd, x, p0);
                        x = rotor_pass(rotors[0].fwd, x, p1);
                        x = rotor_pass(rotors[1].fwd, x, p2);
                        if (x != ct[i]) { ok = false; break; }
                    }
                    if (ok && a == 11 && b == 5 && c == 19) { found = true; break; }
                }
        cout << "[M10 Control 12A] Non-Reflecting 3-Rotor (KRYPTOS-I-II, pos 11/5/19): " << (found ? "PASS" : "FAIL") << endl;
        assert(found);
    }

    // 1. ALL 10x10 = 100 ordered 2-rotor pairs x ALL 26x26 start pos x stepping rates (odometer, coprime (1,3), (1,5), (1,7), (1,11)) x fwd/inv!
    long long r2_configs = 0, r3_configs = 0;
    int r2_hits = 0, r3_hits = 0;
    static const int step_pairs[5][2] = {{1,0}, {1,1}, {1,3}, {1,5}, {1,7}}; // {1,0} = odometer!
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:r2_configs, r2_hits)
    for (int i1 = 0; i1 < (int)rotors.size(); ++i1) {
        for (int i2 = 0; i2 < (int)rotors.size(); ++i2) {
            for (int sp = 0; sp < 5; ++sp) {
                for (int inv_dir = 0; inv_dir < 2; ++inv_dir) {
                    const int* w1 = inv_dir ? rotors[i1].inv : rotors[i1].fwd;
                    const int* w2 = inv_dir ? rotors[i2].inv : rotors[i2].fwd;
                    for (int a = 0; a < 26; ++a) {
                        for (int b = 0; b < 26; ++b) {
                            r2_configs++;
                            bool ok = true;
                            for (int k = 0; k < 24; ++k) {
                                int i = CRIB_POS[k];
                                int p0 = (a + i) % 26;
                                int p1 = (sp == 0) ? ((b + (a + i) / 26) % 26) : ((b + step_pairs[sp][1] * i) % 26);
                                int x = rotor_pass(w2, rotor_pass(w1, CRIB_P_AZ[k], p0), p1);
                                if (x != CRIB_C_AZ[k]) { ok = false; break; }
                            }
                            if (ok) {
                                #pragma omp critical
                                { r2_hits++; cout << "  [12A 2-ROTOR HIT!] " << rotors[i1].name << "+" << rotors[i2].name << endl; }
                            }
                        }
                    }
                }
            }
        }
    }
    // 2. ALL 6x5x4 = 120 3-rotor triples from {ENIGMA I-V + KRYPTOS} x ALL 17,576 start positions x fwd/inv!
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:r3_configs, r3_hits)
    for (int i1 = 0; i1 < 6; ++i1) {
        for (int i2 = 0; i2 < 6; ++i2) {
            if (i2 == i1) continue;
            for (int i3 = 0; i3 < 6; ++i3) {
                if (i3 == i1 || i3 == i2) continue;
                for (int inv_dir = 0; inv_dir < 2; ++inv_dir) {
                    const int* w1 = inv_dir ? rotors[i1].inv : rotors[i1].fwd;
                    const int* w2 = inv_dir ? rotors[i2].inv : rotors[i2].fwd;
                    const int* w3 = inv_dir ? rotors[i3].inv : rotors[i3].fwd;
                    for (int a = 0; a < 26; ++a) {
                        for (int b = 0; b < 26; ++b) {
                            for (int c = 0; c < 26; ++c) {
                                r3_configs++;
                                bool ok = true;
                                for (int k = 0; k < 24; ++k) {
                                    int i = CRIB_POS[k];
                                    int p0 = (a + i) % 26;
                                    int p1 = (b + (a + i) / 26) % 26;
                                    int p2 = (c + (b + (a + i) / 26) / 26) % 26;
                                    int x = rotor_pass(w3, rotor_pass(w2, rotor_pass(w1, CRIB_P_AZ[k], p0), p1), p2);
                                    if (x != CRIB_C_AZ[k]) { ok = false; break; }
                                }
                                if (ok) {
                                    #pragma omp critical
                                    { r3_hits++; cout << "  [12A 3-ROTOR HIT!] " << rotors[i1].name << "-" << rotors[i2].name << "-" << rotors[i3].name << endl; }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    cout << "  -> Non-Reflecting 2-Rotor (" << r2_configs << " configs): " << r2_hits << " hits; "
         << "3-Rotor (" << r3_configs << " configs): " << r3_hits << " hits\n\n";
}

// ============================================================================
// 12B. TRANSPOSITION (K3 MATRICES + RAIL + COLUMNAR W=2..6) x (PROGRESSIVE KEY + CBC L=1..4)
// ============================================================================
static void run_12b_transp_prog_cbc() {
    cout << "=== WAVE 12B: TRANSPOSITION (K3 MATRICES, RAIL, COLUMNAR W=2..6) x PROGRESSIVE KEY & CBC ===" << endl;
    vector<vector<int>> perms;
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
    for (int W = 2; W <= 6; ++W) {
        vector<int> ord(W); iota(ord.begin(), ord.end(), 0);
        do {
            vector<int> p(97); int idx = 0;
            for (int r = 0; r < W; ++r)
                for (int pos = ord[r]; pos < 97; pos += W) p[idx++] = pos;
            perms.push_back(p);
            vector<int> invp(97); for (int i = 0; i < 97; ++i) invp[p[i]] = i;
            perms.push_back(move(invp));
        } while (next_permutation(ord.begin(), ord.end()));
    }
    long long prog_checked = 0, cbc_checked = 0;
    int prog_hits = 0, cbc_hits = 0;
    #pragma omp parallel for schedule(dynamic, 16) reduction(+:prog_checked, cbc_checked, prog_hits, cbc_hits)
    for (int pi = 0; pi < (int)perms.size(); ++pi) {
        const auto& perm = perms[pi];
        // 1. Transp x Progressive Key (B=P, S=1..25, P=2..11, AZ & KA, Vig & Beau, both orders!)
        for (int order = 0; order < 2; ++order) {
            for (int alph = 0; alph < 2; ++alph) {
                for (int mode = 0; mode < 2; ++mode) {
                    for (int P = 2; P <= 11; ++P) {
                        for (int S = 1; S < 26; ++S) {
                            prog_checked++;
                            int kv[12]; fill(kv, kv + P, -1);
                            bool ok = true;
                            for (int i = 0; i < 97; ++i) {
                                int p = P_az[perm[i]]; if (p < 0) continue;
                                int ci = alph ? C_ka[i] : C_az[i];
                                int pi_a = alph ? ka_inv[p] : p;
                                int kp = (order == 0) ? perm[i] : i;
                                int k = (mode == 0) ? (ci - pi_a + 26) % 26 : (ci + pi_a) % 26;
                                k = ((k - S * (kp / P)) % 26 + 26) % 26;
                                int r = kp % P;
                                if (kv[r] == -1) kv[r] = k; else if (kv[r] != k) { ok = false; break; }
                            }
                            if (!ok) continue;
                            int miss = 0; for (int r = 0; r < P; ++r) if (kv[r] == -1) { kv[r] = 0; miss++; }
                            if (miss > 1) continue;
                            int pt[97];
                            for (int i = 0; i < 97; ++i) {
                                int ci = alph ? C_ka[i] : C_az[i];
                                int kp = (order == 0) ? perm[i] : i;
                                int k = (kv[kp % P] + S * (kp / P)) % 26;
                                int pi_a = (mode == 0) ? (ci - k + 26) % 26 : (k - ci + 26) % 26;
                                pt[perm[i]] = alph ? ka_fwd[pi_a] : pi_a;
                            }
                            double qg = score_qg(pt, 97);
                            if (qg > -5.0) {
                                #pragma omp critical
                                { prog_hits++; cout << "  [12B TRANSP+PROG HIT!] pi=" << pi << " P=" << P << " S=" << S << " qg=" << qg << " PT=" << to_str_az(pt, 97) << endl; }
                            }
                        }
                    }
                }
            }
        }
        // 2. Transp x CBC-Periodic (L=1..4, P=2..10, AZ & KA, order=1: Transp then CBC!)
        for (int alph = 0; alph < 2; ++alph) {
            const int* Cu = alph ? C_ka : C_az;
            for (int L = 1; L <= 4; ++L) {
                for (int sc : {1, -1}) {
                    for (int P = 2; P <= 10; ++P) {
                        cbc_checked++;
                        int kv[12]; fill(kv, kv + P, -1);
                        bool ok = true;
                        for (int i = L; i < 97; ++i) {
                            int p = P_az[perm[i]]; if (p < 0) continue;
                            int pi_a = alph ? ka_inv[p] : p;
                            int k = ((Cu[i] - pi_a - sc * Cu[i - L]) % 26 + 26) % 26;
                            int r = i % P;
                            if (kv[r] == -1) kv[r] = k; else if (kv[r] != k) { ok = false; break; }
                        }
                        if (!ok) continue;
                        int miss = 0; for (int r = 0; r < P; ++r) if (kv[r] == -1) { kv[r] = 0; miss++; }
                        if (miss > 1) continue;
                        int pt[97];
                        for (int i = 0; i < 97; ++i) {
                            int pc = (i >= L) ? Cu[i - L] : 0;
                            int pi_a = ((Cu[i] - sc * pc - kv[i % P]) % 26 + 26) % 26;
                            pt[perm[i]] = alph ? ka_fwd[pi_a] : pi_a;
                        }
                        double qg = score_qg(pt, 97);
                        if (qg > -5.0) {
                            #pragma omp critical
                            { cbc_hits++; cout << "  [12B TRANSP+CBC HIT!] pi=" << pi << " L=" << L << " P=" << P << " qg=" << qg << " PT=" << to_str_az(pt, 97) << endl; }
                        }
                    }
                }
            }
        }
    }
    cout << "  -> Transp (" << perms.size() << " perms) x Progressive (" << prog_checked << " configs): " << prog_hits
         << " hits; x CBC (" << cbc_checked << " configs): " << cbc_hits << " hits\n\n";
}

// ============================================================================
// 12C. MATHEMATICAL, COORDINATE & BERLIN-CLOCK KEYSTREAMS (AZ/KA + ARBITRARY-26!)
// ============================================================================
static void run_12c_math_and_clock_streams() {
    cout << "=== WAVE 12C: MATHEMATICAL, COORDINATE & BERLIN-CLOCK KEYSTREAMS (AZ/KA + ARBITRARY-26!) ===" << endl;
    vector<pair<string, vector<int>>> streams;
    // Digits of pi, e, phi, sqrt(2), primes mod 26, Fibonacci mod 26, squares mod 26, triangular mod 26, coordinates & dates
    string pi_d = "31415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679821480865132823066470938446095505822317253594081284811174502841027019385211055596446229489549303819";
    string e_d  = "27182818284590452353602874713526624977572470936999595749669676277240766303535475945713821785251664274274663919320030599218174135966290435729003342952605956307381323286279434907632338298807531952510190";
    string phi_d= "16180339887498948482045868343656381177203091798057628621354486227052604628189024497072072041893911374847540880753868917521266338622235369317931800607667263544333890865959395829056383226613199282902678";
    auto add_digit_str = [&](const string& nm, const string& ds) {
        vector<int> v1, v2;
        for (char c : ds) v1.push_back(c - '0');
        for (size_t i = 0; i + 1 < ds.size(); i += 2) v2.push_back(((ds[i]-'0')*10 + (ds[i+1]-'0')) % 26);
        streams.push_back({nm + "_1dig", v1});
        streams.push_back({nm + "_2dig", v2});
    };
    add_digit_str("pi", pi_d); add_digit_str("e", e_d); add_digit_str("phi", phi_d);
    // Primes mod 26
    vector<int> prm, fib, sq, tri;
    for (int x = 2; prm.size() < 200; ++x) {
        bool p = true; for (int d = 2; d * d <= x; ++d) if (x % d == 0) { p = false; break; }
        if (p) prm.push_back(x % 26);
    }
    int f0 = 1, f1 = 1;
    for (int i = 0; i < 200; ++i) { fib.push_back(f0 % 26); int fn = (f0 + f1) % 26; f0 = f1; f1 = fn; }
    for (int i = 0; i < 200; ++i) { sq.push_back((i * i) % 26); tri.push_back((i * (i + 1) / 2) % 26); }
    streams.push_back({"primes_mod26", prm});
    streams.push_back({"fibonacci_mod26", fib});
    streams.push_back({"squares_mod26", sq});
    streams.push_back({"triangular_mod26", tri});
    // Repeat K2 coordinates & Berlin dates
    auto add_rep = [&](const string& nm, const string& pat) {
        vector<int> v;
        while (v.size() < 200) for (char c : pat) v.push_back(c - '0');
        streams.push_back({nm, v});
    };
    add_rep("k2_coords", "38576577844");
    add_rep("berlin_wall_fall", "19891109");
    add_rep("kryptos_dedication", "19901103");

    int math_hits = 0;
    for (auto& [nm, st] : streams) {
        for (int off = 0; off + 97 <= (int)st.size(); ++off) {
            for (int ao = 0; ao < 2; ++ao) {
                for (int m = 0; m < 2; ++m) {
                    int f_p[26], inv_f[26]; fill(f_p, f_p+26, -1); fill(inv_f, inv_f+26, -1);
                    bool ok = true;
                    for (int i = 0; i < 24; ++i) {
                        int pos = CRIB_POS[i], p = CRIB_P_AZ[i];
                        int c = ao ? CRIB_C_KA[i] : CRIB_C_AZ[i];
                        int k = st[off + pos];
                        int y = (m == 0) ? ((c - k) % 26 + 26) % 26 : ((k - c) % 26 + 26) % 26;
                        if (f_p[p] == -1) { if (inv_f[y] != -1) { ok = false; break; } f_p[p] = y; inv_f[y] = p; }
                        else if (f_p[p] != y) { ok = false; break; }
                    }
                    if (ok) {
                        int ys[97];
                        for (int i = 0; i < 97; ++i) {
                            int c = ao ? C_ka[i] : C_az[i];
                            ys[i] = (m == 0) ? ((c - st[off + i]) % 26 + 26) % 26 : ((st[off + i] - c) % 26 + 26) % 26;
                        }
                        double ic = compute_ic(ys, 97);
                        math_hits++;
                        cout << "  [12C MATH-26! HIT] " << nm << " off=" << off << " ao=" << ao << " m=" << m << " IC=" << ic << endl;
                    }
                }
            }
        }
    }
    cout << "  -> Math/Coordinate/Date Streams (Arbitrary-26! bijection across all offsets): " << math_hits << " hits\n\n";
}

// ============================================================================
// 12D. GLTHR W-SPLIT GROUP-A (46) & GROUP-B (46) INDEPENDENT-KEY CHECK
// ============================================================================
static void run_12d_w_split_groups() {
    cout << "=== WAVE 12D: W-DELIMITED GROUP-A (46) & GROUP-B (46) INDEPENDENT-KEY CHECK ===" << endl;
    // W positions in K4: 20, 36, 48, 58, 74 -> 6 segments:
    //   Seg 0: [0..19] (20)  -> Group A
    //   Seg 1: [21..35] (15) -> Group B (contains EASTNORTHEAST at local 0..12!)
    //   Seg 2: [37..47] (11) -> Group A
    //   Seg 3: [49..57] (9)  -> Group B
    //   Seg 4: [59..73] (15) -> Group A (contains BERLINCLOCK at local 4..14!)
    //   Seg 5: [75..96] (22) -> Group B
    // Notice: EASTNORTHEAST is ENTIRELY in Group B (Seg 1), and BERLINCLOCK is ENTIRELY in Group A (Seg 4)!!
    // Check if Group B alone (13 cribs) or Group A alone (11 cribs) has a clean periodic key P=2..9 in AZ or KA!
    int ga_hits = 0, gb_hits = 0;
    for (int grp = 0; grp < 2; ++grp) {
        int st = (grp == 0) ? 13 : 0;
        int ed = (grp == 0) ? 24 : 13;
        for (int alph = 0; alph < 2; ++alph) {
            for (int mode = 0; mode < 3; ++mode) {
                for (int P = 2; P <= 7; ++P) {
                    int kv[8]; fill(kv, kv + P, -1);
                    bool ok = true;
                    for (int i = st; i < ed; ++i) {
                        int p = alph ? CRIB_P_KA[i] : CRIB_P_AZ[i];
                        int c = alph ? CRIB_C_KA[i] : CRIB_C_AZ[i];
                        int k = (mode == 0) ? (c - p + 26) % 26 : (mode == 1) ? (c + p) % 26 : (p - c + 26) % 26;
                        int r = (i - st) % P;
                        if (kv[r] == -1) kv[r] = k; else if (kv[r] != k) { ok = false; break; }
                    }
                    if (ok) {
                        if (grp == 0) ga_hits++; else gb_hits++;
                        cout << "  [12D GROUP-" << (grp==0?"A(BERLINCLOCK)":"B(EASTNORTHEAST)")
                             << " PERIODIC SURVIVOR] alph=" << (alph?"KA":"AZ") << " m=" << mode << " P=" << P << "\n";
                    }
                }
            }
        }
    }
    cout << "  -> W-Split Independent Group-A(P<=7) survivors: " << ga_hits << ", Group-B(P<=7) survivors: " << gb_hits << "\n\n";
}

int main(int argc, char** argv) {
    if (argc < 2) { cerr << "Usage: " << argv[0] << " <quadgrams.bin>\n"; return 1; }
    init_tables();
    {
        ifstream f(argv[1], ios::binary);
        if (!f) { cerr << "Failed to open quadgrams.bin\n"; return 1; }
        f.read(reinterpret_cast<char*>(QG), sizeof(QG));
    }
    run_12a_nonreflector_rotors();
    run_12b_transp_prog_cbc();
    run_12c_math_and_clock_streams();
    run_12d_w_split_groups();
    return 0;
}
