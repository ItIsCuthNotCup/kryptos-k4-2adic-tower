#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <array>
#include <algorithm>
#include <cassert>
#include <iomanip>

using namespace std;

// M16-remediated canonical classical cipher verification for CIA Kryptos K4:
// 1. Exact algebraic periodic bijection feasibility check for P = 2..26 (any 26-letter alphabet).
// 2. Genuine end-to-end M10 positive controls exercising the ACTUAL outer 130,403-keyword loop
//    for Quagmire (P=22), CTAK (L=7, Vig & VBf), and PTAK (L=7, Vig & VBf).
// 3. Exhaustive sweep of ALL 12 open Quagmire periods P in {8,11,12,13,16,18,19,20,22,23,24,26}
//    across 130,403 unique keyword alphabets x 5 pairings [(KW,KW),(KW,AZ),(AZ,KW),(KW,KA),(KA,KW)]
//    x 2 modes [Vig, Bft] (d=0), reporting exact crib_consistent and covered-IC counts.
// 4. Exhaustive sweep of K4 2-alphabet CTAK (L=1..25) and PTAK (L=1..9) using the EXACT
//    M10-verified eval_ctak / eval_ptak functions across 130,403 KWs x fixed in {AZ,KA,AZ_REV,KA_REV}
//    x 3 modes {Vig, Bft, VBf} (d=0) x all 7 non-trivial 2-alphabet (Ap, Ac, Ak) patterns.

const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
const string AZ_STR = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
const string KA_STR = "KRYPTOSABCDEFGHIJLMNQUVWXZ";

struct Alph {
    string name;
    array<int, 26> fwd;
    array<int, 26> inv;
};

Alph make_alph(const string& s, const string& name) {
    Alph a;
    a.name = name;
    for (int i = 0; i < 26; ++i) {
        a.fwd[i] = s[i] - 'A';
        a.inv[a.fwd[i]] = i;
    }
    return a;
}

double calc_ic(const int* pt, int n) {
    if (n < 2) return 0.0;
    int cnt[26] = {0};
    for (int i = 0; i < n; ++i) cnt[pt[i]]++;
    int s = 0;
    for (int c = 0; c < 26; ++c) s += cnt[c] * (cnt[c] - 1);
    return (double)s / (n * (n - 1));
}

struct CribEqs {
    int ctak_idx[26][24];
    int ctak_cnt[26];
    int ptak_idx[10][24];
    int ptak_cnt[10];
};

CribEqs build_crib_eqs(const int* P_crib) {
    CribEqs eqs{};
    for (int L = 1; L <= 25; ++L) {
        int c = 0;
        for (int i = L; i < 97; ++i) {
            if (P_crib[i] >= 0) eqs.ctak_idx[L][c++] = i;
        }
        eqs.ctak_cnt[L] = c;
    }
    for (int L = 1; L <= 9; ++L) {
        int c = 0;
        for (int i = L; i < 97; ++i) {
            if (P_crib[i] >= 0 && P_crib[i - L] >= 0) eqs.ptak_idx[L][c++] = i;
        }
        eqs.ptak_cnt[L] = c;
    }
    return eqs;
}

// Evaluate periodic Quagmire (d=0 tableau alignment) on ciphertext C[97] with cribs P_crib[97]
// mode=0: C = Ac[(Ap^-1(P) + k) % 26]  (Vigenere-like)
// mode=1: C = Ac[(k - Ap^-1(P)) % 26]  (Beaufort-like)
bool eval_quag(const int* C, const int* P_crib, int P, const Alph& Ap, const Alph& Ac, int mode, double& ic_out, int* pt_out) {
    int key[30];
    for (int r = 0; r < P; ++r) key[r] = -1;
    for (int i = 0; i < 97; ++i) {
        if (P_crib[i] < 0) continue;
        int pi = Ap.inv[P_crib[i]], ci = Ac.inv[C[i]];
        int k = (mode == 0) ? (ci - pi + 26) % 26 : (ci + pi) % 26;
        int r = i % P;
        if (key[r] == -1) key[r] = k;
        else if (key[r] != k) return false;
    }
    // Compute IC ONLY over positions whose residue r has a known crib key (avoiding arbitrary key fills)
    int dec_cnt = 0;
    int covered[97];
    for (int i = 0; i < 97; ++i) {
        int r = i % P;
        if (key[r] >= 0) {
            int ci = Ac.inv[C[i]];
            int pi = (mode == 0) ? (ci - key[r] + 26) % 26 : (key[r] - ci + 26) % 26;
            pt_out[i] = Ap.fwd[pi];
            covered[dec_cnt++] = pt_out[i];
        } else {
            pt_out[i] = -1;
        }
    }
    ic_out = (dec_cnt >= 2) ? calc_ic(covered, dec_cnt) : 0.0;
    return true;
}

// Evaluate CTAK (d=0): k_i = Ak^-1(C[i - L])
// mode=0 (Vig):  Ac^-1(C_i) = (Ap^-1(P_i) + Ak^-1(K_i)) mod 26
// mode=1 (Bft):  Ac^-1(C_i) = (Ak^-1(K_i) - Ap^-1(P_i)) mod 26
// mode=2 (VBf):  Ac^-1(C_i) = (Ap^-1(P_i) - Ak^-1(K_i)) mod 26
// Aborts early once misses > max_misses; returns true iff misses == 0 (exact crib match).
// Whenever misses <= max_misses, matched == total - misses is exact.
inline bool eval_ctak(const int* C, const int* P_crib, const CribEqs& eqs, int L,
                      const Alph& Ap, const Alph& Ac, const Alph& Ak, int mode,
                      int max_misses, int& matched, int& total) {
    const int n_eq = eqs.ctak_cnt[L];
    const int* idxs = eqs.ctak_idx[L];
    total = n_eq;
    int misses = 0;
    for (int t = 0; t < n_eq; ++t) {
        int i = idxs[t];
        int pi = Ap.inv[P_crib[i]], ci = Ac.inv[C[i]], ki = Ak.inv[C[i - L]];
        int pred_ci = (mode == 0) ? (pi + ki) : (mode == 1 ? (ki - pi + 26) : (pi - ki + 26));
        if (pred_ci >= 26) pred_ci -= 26;
        if (pred_ci != ci) {
            if (++misses > max_misses) {
                matched = -1;
                return false;
            }
        }
    }
    matched = n_eq - misses;
    return misses == 0 && n_eq > 0;
}

// Evaluate PTAK (d=0): k_i = Ak^-1(P[i - L])
inline bool eval_ptak(const int* C, const int* P_crib, const CribEqs& eqs, int L,
                      const Alph& Ap, const Alph& Ac, const Alph& Ak, int mode,
                      int max_misses, int& matched, int& total) {
    const int n_eq = eqs.ptak_cnt[L];
    const int* idxs = eqs.ptak_idx[L];
    total = n_eq;
    int misses = 0;
    for (int t = 0; t < n_eq; ++t) {
        int i = idxs[t];
        int pi = Ap.inv[P_crib[i]], ci = Ac.inv[C[i]], ki = Ak.inv[P_crib[i - L]];
        int pred_ci = (mode == 0) ? (pi + ki) : (mode == 1 ? (ki - pi + 26) : (pi - ki + 26));
        if (pred_ci >= 26) pred_ci -= 26;
        if (pred_ci != ci) {
            if (++misses > max_misses) {
                matched = -1;
                return false;
            }
        }
    }
    matched = n_eq - misses;
    return misses == 0 && n_eq > 0;
}

// Decrypt CTAK positions i = L..96 and compute IC
double decrypt_ctak_ic(const int* C, int L, const Alph& Ap, const Alph& Ac, const Alph& Ak, int mode) {
    int dec[97];
    int dn = 0;
    for (int i = L; i < 97; ++i) {
        int ci = Ac.inv[C[i]], ki = Ak.inv[C[i - L]];
        int pi = (mode == 0) ? (ci - ki + 26) % 26 : (mode == 1 ? (ki - ci + 26) % 26 : (ci + ki) % 26);
        dec[dn++] = Ap.fwd[pi];
    }
    return calc_ic(dec, dn);
}

// Propagate PTAK (L <= 9) forward and backward from EASTNORTHEAST seed P_crib[21..21+L-1]
// Returns full 97-char decrypted IC and sets all_24_cribs_match
double decrypt_ptak_ic(const int* C, const int* P_crib, int L, const Alph& Ap, const Alph& Ac, const Alph& Ak,
                       int mode, bool& all_24_cribs_match) {
    int dec[97];
    for (int i = 0; i < 97; ++i) dec[i] = -1;
    for (int k = 0; k < L; ++k) dec[21 + k] = P_crib[21 + k];
    // Propagate forward from 21+L to 96
    for (int i = 21 + L; i < 97; ++i) {
        int ci = Ac.inv[C[i]], ki = Ak.inv[dec[i - L]];
        int pi = (mode == 0) ? (ci - ki + 26) % 26 : (mode == 1 ? (ki - ci + 26) % 26 : (ci + ki) % 26);
        dec[i] = Ap.fwd[pi];
    }
    // Propagate backward from 21+L-1 down to L
    for (int i = 21 + L - 1; i >= L; --i) {
        int ci = Ac.inv[C[i]], pi = Ap.inv[dec[i]];
        int ki = (mode == 0) ? (ci - pi + 26) % 26 : (mode == 1 ? (ci + pi) % 26 : (pi - ci + 26) % 26);
        dec[i - L] = Ak.fwd[ki];
    }
    all_24_cribs_match = true;
    for (int i = 0; i < 97; ++i) {
        if (P_crib[i] >= 0 && dec[i] != P_crib[i]) all_24_cribs_match = false;
    }
    return calc_ic(dec, 97);
}

int main(int argc, char** argv) {
    int C4[97], P4[97];
    for (int i = 0; i < 97; ++i) { C4[i] = K4[i] - 'A'; P4[i] = -1; }
    string c1 = "EASTNORTHEAST", c2 = "BERLINCLOCK";
    for (int k = 0; k < (int)c1.size(); ++k) P4[21 + k] = c1[k] - 'A';
    for (int k = 0; k < (int)c2.size(); ++k) P4[63 + k] = c2[k] - 'A';
    CribEqs eqs = build_crib_eqs(P4);

    Alph AZ = make_alph(AZ_STR, "AZ");
    Alph KA = make_alph(KA_STR, "KA");
    string az_rev_str = AZ_STR; reverse(az_rev_str.begin(), az_rev_str.end());
    string ka_rev_str = KA_STR; reverse(ka_rev_str.begin(), ka_rev_str.end());
    Alph AZ_REV = make_alph(az_rev_str, "AZ_REV");
    Alph KA_REV = make_alph(ka_rev_str, "KA_REV");
    const array<Alph, 4> fixed_a = {AZ, KA, AZ_REV, KA_REV};

    // Portable wordlist path with explicit open/non-empty validation
    string kw_path = (argc > 1) ? string(argv[1]) : string("kw_alphabets.txt");
    ifstream fin(kw_path);
    if (!fin) {
        cerr << "Error: cannot open keyword alphabet file: " << kw_path << "\n";
        return 1;
    }

    vector<Alph> kws;
    kws.reserve(131072);
    string line;
    int berlin_idx = -1, shadow_idx = -1;
    while (getline(fin, line)) {
        if (line.size() < 26) continue;
        string alph_str = line.substr(0, 26);
        string kw_name = (line.size() > 27) ? line.substr(27) : alph_str.substr(0, 8);
        if (kw_name == "BERLIN") berlin_idx = (int)kws.size();
        if (kw_name == "SHADOW") shadow_idx = (int)kws.size();
        kws.push_back(make_alph(alph_str, kw_name));
    }
    if (kws.empty()) {
        cerr << "Error: loaded 0 valid keyword alphabets from: " << kw_path << "\n";
        return 1;
    }
    cout << "Loaded " << kws.size() << " unique keyword alphabets (BERLIN idx=" << berlin_idx
         << ", SHADOW idx=" << shadow_idx << ").\n\n";

    // =========================================================================
    // 1. EXACT ALGEBRAIC BIJECTION CONTRADICTION CHECK FOR P = 2..26
    // =========================================================================
    cout << "=== 1. EXACT PERIODIC BIJECTION FEASIBILITY ON K4 CRIBS (P=2..26) ===\n";
    vector<int> open_P, closed_P;
    for (int P = 2; P <= 26; ++P) {
        bool contradiction = false;
        for (int i = 0; i < 97 && !contradiction; ++i) if (P4[i] >= 0) {
            for (int j = i + P; j < 97; j += P) if (P4[j] >= 0) {
                if ((P4[i] == P4[j]) != (C4[i] == C4[j])) { contradiction = true; break; }
            }
        }
        if (contradiction) closed_P.push_back(P);
        else open_P.push_back(P);
    }
    cout << "  Algebraically IMPOSSIBLE for ANY periodic bijection (any 26-letter alphabet): ";
    for (int p : closed_P) cout << p << " ";
    cout << "\n  Algebraically OPEN periods: ";
    for (int p : open_P) cout << p << " ";
    cout << "\n\n";

    // =========================================================================
    // 2. END-TO-END M10 SYNTHETIC POSITIVE CONTROLS (OUTER 130,403-KW LOOP!)
    // =========================================================================
    cout << "=== 2. END-TO-END M10 POSITIVE CONTROLS (FULL 130,403-KEYWORD LOOP) ===\n";
    string spt = "BETWEENSUBTLESHADINGAEASTNORTHEASTTHEABSENCEOFLIGHTLIESTHENUANCBERLINCLOCKTHEEARTHSMAGNETICFIELDX";
    int SP[97]; for (int i = 0; i < 97; ++i) SP[i] = spt[i] - 'A';
    const Alph& KW_T = (berlin_idx >= 0) ? kws[berlin_idx] : kws[0];

    // M10-A: Planted Quagmire P=22 (Ap=KA, Ac=BERLIN, mode=0, arbitrary 22-letter key)
    int SC_q22[97];
    for (int i = 0; i < 97; ++i) {
        int k = (3 * (i % 22) + 5) % 26;
        SC_q22[i] = KW_T.fwd[(KA.inv[SP[i]] + k) % 26];
    }
    int m10_q22_found = 0, pt_buf[97];
    double m10_q22_ic = 0;
    for (const auto& kw : kws) {
        double ic = 0;
        if (eval_quag(SC_q22, P4, 22, KA, kw, 0, ic, pt_buf)) {
            if (kw.name == KW_T.name) { m10_q22_found = 1; m10_q22_ic = ic; }
        }
    }
    cout << "  M10-A Quagmire P=22 (KA / " << KW_T.name << "): recovered=" << m10_q22_found
         << " (covered IC=" << fixed << setprecision(5) << m10_q22_ic << ") -> " << (m10_q22_found ? "PASS" : "FAIL") << "\n";
    assert(m10_q22_found == 1);

    // M10-B: Planted CTAK L=7 (Ap=KA, Ac=BERLIN, Ak=KA, mode=0 Vig)
    int SC_ctak[97];
    for (int i = 0; i < 97; ++i) {
        int ki = (i < 7) ? (i + 3) : KA.inv[SC_ctak[i - 7]];
        SC_ctak[i] = KW_T.fwd[(KA.inv[SP[i]] + ki) % 26];
    }
    int m10_ctak_found = 0;
    double m10_ctak_ic = 0;
    for (const auto& kw : kws) {
        int m = 0, tot = 0;
        if (eval_ctak(SC_ctak, P4, eqs, 7, KA, kw, KA, 0, 2, m, tot) && kw.name == KW_T.name) {
            m10_ctak_found = 1;
            m10_ctak_ic = decrypt_ctak_ic(SC_ctak, 7, KA, kw, KA, 0);
        }
    }
    cout << "  M10-B CTAK L=7 (KA / " << KW_T.name << " / KA, Vig): recovered=" << m10_ctak_found
         << " (dec IC=" << setprecision(5) << m10_ctak_ic << ") -> " << (m10_ctak_found ? "PASS" : "FAIL") << "\n";
    assert(m10_ctak_found == 1);

    // M10-C: Planted PTAK L=7 (Ap=KA, Ac=BERLIN, Ak=KA, mode=0 Vig)
    int SC_ptak[97];
    for (int i = 0; i < 97; ++i) {
        int ki = (i < 7) ? (i + 3) : KA.inv[SP[i - 7]];
        SC_ptak[i] = KW_T.fwd[(KA.inv[SP[i]] + ki) % 26];
    }
    int m10_ptak_found = 0;
    double m10_ptak_ic = 0;
    bool m10_ptak_all24 = false;
    for (const auto& kw : kws) {
        int m = 0, tot = 0;
        if (eval_ptak(SC_ptak, P4, eqs, 7, KA, kw, KA, 0, 2, m, tot) && kw.name == KW_T.name) {
            m10_ptak_found = 1;
            m10_ptak_ic = decrypt_ptak_ic(SC_ptak, P4, 7, KA, kw, KA, 0, m10_ptak_all24);
        }
    }
    cout << "  M10-C PTAK L=7 (KA / " << KW_T.name << " / KA, Vig): recovered=" << m10_ptak_found
         << " (dec IC=" << setprecision(5) << m10_ptak_ic << ", full24=" << m10_ptak_all24
         << ") -> " << ((m10_ptak_found && m10_ptak_all24) ? "PASS" : "FAIL") << "\n";
    assert(m10_ptak_found == 1 && m10_ptak_all24);

    // M10-D: Planted Variant Beaufort (mode=2) CTAK L=7 & PTAK L=7 (verifies mode=2 end-to-end)
    int SC_ctak_vbf[97], SC_ptak_vbf[97];
    for (int i = 0; i < 97; ++i) {
        int kic = (i < 7) ? (i + 3) : KA.inv[SC_ctak_vbf[i - 7]];
        SC_ctak_vbf[i] = KW_T.fwd[(KA.inv[SP[i]] - kic + 26) % 26];
        int kip = (i < 7) ? (i + 3) : KA.inv[SP[i - 7]];
        SC_ptak_vbf[i] = KW_T.fwd[(KA.inv[SP[i]] - kip + 26) % 26];
    }
    int m10_cvbf_found = 0, m10_pvbf_found = 0;
    bool m10_pvbf_all24 = false;
    for (const auto& kw : kws) {
        int m = 0, tot = 0;
        if (eval_ctak(SC_ctak_vbf, P4, eqs, 7, KA, kw, KA, 2, 2, m, tot) && kw.name == KW_T.name) m10_cvbf_found = 1;
        if (eval_ptak(SC_ptak_vbf, P4, eqs, 7, KA, kw, KA, 2, 2, m, tot) && kw.name == KW_T.name) {
            m10_pvbf_found = 1;
            decrypt_ptak_ic(SC_ptak_vbf, P4, 7, KA, kw, KA, 2, m10_pvbf_all24);
        }
    }
    cout << "  M10-D CTAK/PTAK L=7 (KA / " << KW_T.name << " / KA, VBf mode=2): ctak=" << m10_cvbf_found
         << ", ptak=" << m10_pvbf_found << " (full24=" << m10_pvbf_all24 << ") -> "
         << ((m10_cvbf_found && m10_pvbf_found && m10_pvbf_all24) ? "PASS" : "FAIL") << "\n\n";
    assert(m10_cvbf_found == 1 && m10_pvbf_found == 1 && m10_pvbf_all24);

    // =========================================================================
    // 3. EXHAUSTIVE SWEEP OF ALL OPEN QUAGMIRE PERIODS (INCLUDING P=22!)
    //    5 pairings: (KW,KW), (KW,AZ), (AZ,KW), (KW,KA), (KA,KW) x 2 modes (d=0)
    // =========================================================================
    cout << "=== 3. OPEN QUAGMIRE PERIODS (130,403 KWs x 5 PAIRINGS x 2 MODES, d=0) ===\n";
    cout << "  (Note: Tests Quagmire I/II/III + restricted Quagmire IV with >=1 alphabet in {AZ,KA}.)\n";
    for (int P : open_P) {
        long long crib_ok = 0, ic_ge_055 = 0, ic_ge_060 = 0;
        double max_ic = 0;
        string best_desc = "none";
        for (const auto& kw : kws) {
            const Alph* aps[5] = {&kw, &kw, &AZ, &kw, &KA};
            const Alph* acs[5] = {&kw, &AZ, &kw, &KA, &kw};
            const char* pnm[5] = {"KW/KW", "KW/AZ", "AZ/KW", "KW/KA", "KA/KW"};
            for (int pair_i = 0; pair_i < 5; ++pair_i) {
                for (int mode = 0; mode < 2; ++mode) {
                    double ic = 0;
                    if (eval_quag(C4, P4, P, *aps[pair_i], *acs[pair_i], mode, ic, pt_buf)) {
                        crib_ok++;
                        if (ic >= 0.055) ic_ge_055++;
                        if (ic >= 0.060) ic_ge_060++;
                        if (ic > max_ic) {
                            max_ic = ic;
                            best_desc = kw.name + " [" + pnm[pair_i] + " m=" + to_string(mode) + "]";
                        }
                    }
                }
            }
        }
        cout << "  P=" << setw(2) << P << ": crib_consistent=" << setw(7) << crib_ok
             << ", covered_IC>=0.055: " << setw(5) << ic_ge_055
             << ", covered_IC>=0.060: " << setw(4) << ic_ge_060
             << ", max_covered_IC=" << setprecision(5) << max_ic << " (" << best_desc << ")\n";
    }
    cout << "\n";

    // =========================================================================
    // 4. EXHAUSTIVE K4 2-ALPHABET CTAK (L=1..25) & PTAK (L=1..9) SWEEPS (d=0)
    //    130,403 KWs x fixed in {AZ, KA, AZ_REV, KA_REV} x 3 modes {Vig, Bft, VBf}
    //    ALL 7 non-trivial 2-alphabet (Ap, Ac, Ak) patterns:
    //      (KW,KW,KW) [once/KW], (KW,fx,fx), (fx,KW,fx), (fx,fx,KW),
    //      (KW,KW,fx), (KW,fx,KW), (fx,KW,KW)  => 1 + 6*4 = 25 patterns per (KW,L,mode)
    // =========================================================================
    const char* mode_nm[3] = {"Vig", "Bft", "VBf"};
    const char* pat_nm[7] = {"(KW,KW,KW)", "(KW,fx,fx)", "(fx,KW,fx)", "(fx,fx,KW)",
                             "(KW,KW,fx)", "(KW,fx,KW)", "(fx,KW,KW)"};

    cout << "=== 4A. K4 2-ALPHABET CTAK SWEEP (L=1..25, 130,403 KWs x 25 PATTERNS x 3 MODES, d=0) ===\n";
    cout << "  (Scope: >=1 alphabet in {AZ, KA, AZ_REV, KA_REV} or (KW,KW,KW); all 7 non-trivial patterns; d=0.)\n";
    long long ctak_total_cfg = 0, ctak_exact = 0, ctak_nm1 = 0, ctak_nm2 = 0;
    for (int L = 1; L <= 25; ++L) {
        long long l_cfg = 0, l_exact = 0, l_nm1 = 0, l_nm2 = 0;
        for (const auto& kw : kws) {
            for (int mode = 0; mode < 3; ++mode) {
                auto check_one = [&](const Alph& Ap, const Alph& Ac, const Alph& Ak, int pat_i, const string& fx_nm) {
                    l_cfg++;
                    int matched = -1, tot = 0;
                    bool ex = eval_ctak(C4, P4, eqs, L, Ap, Ac, Ak, mode, 2, matched, tot);
                    if (ex) {
                        l_exact++;
                        l_nm1++;
                        l_nm2++;
                        double ic = decrypt_ctak_ic(C4, L, Ap, Ac, Ak, mode);
                        cout << "  [CTAK EXACT HIT] L=" << L << " kw=" << kw.name << " fx=" << fx_nm
                             << " pat=" << pat_nm[pat_i] << " mode=" << mode_nm[mode]
                             << " " << matched << "/" << tot << " dec_IC=" << setprecision(5) << ic << "\n";
                    } else if (matched >= 0) {
                        int misses = tot - matched;
                        if (misses <= 1) l_nm1++;
                        if (misses <= 2) l_nm2++;
                    }
                };
                // Pattern 0: (KW, KW, KW) tested ONCE per KW
                check_one(kw, kw, kw, 0, "-");
                // Patterns 1..6 across 4 fixed alphabets
                for (const auto& fx : fixed_a) {
                    check_one(kw, fx, fx, 1, fx.name);
                    check_one(fx, kw, fx, 2, fx.name);
                    check_one(fx, fx, kw, 3, fx.name);
                    check_one(kw, kw, fx, 4, fx.name);
                    check_one(kw, fx, kw, 5, fx.name);
                    check_one(fx, kw, kw, 6, fx.name);
                }
            }
        }
        ctak_total_cfg += l_cfg;
        ctak_exact += l_exact;
        ctak_nm1 += l_nm1;
        ctak_nm2 += l_nm2;
        cout << "  CTAK L=" << setw(2) << L << " (tot=" << setw(2) << eqs.ctak_cnt[L]
             << "): configs=" << l_cfg
             << ", crib_exact(ok==tot)=" << l_exact
             << ", ok>=tot-1=" << l_nm1
             << ", ok>=tot-2=" << l_nm2 << "\n";
    }
    cout << "  CTAK TOTAL (L=1..25): configs=" << ctak_total_cfg
         << ", crib_exact(ok==tot)=" << ctak_exact
         << ", ok>=tot-1=" << ctak_nm1
         << ", ok>=tot-2=" << ctak_nm2 << "\n\n";

    cout << "=== 4B. K4 2-ALPHABET PTAK SWEEP (L=1..9, 130,403 KWs x 25 PATTERNS x 3 MODES, d=0) ===\n";
    cout << "  (Scope: >=1 alphabet in {AZ, KA, AZ_REV, KA_REV} or (KW,KW,KW); all 7 non-trivial patterns; d=0.)\n";
    long long ptak_total_cfg = 0, ptak_exact = 0, ptak_exact_full24 = 0, ptak_nm1 = 0, ptak_nm2 = 0;
    for (int L = 1; L <= 9; ++L) {
        long long l_cfg = 0, l_exact = 0, l_full24 = 0, l_nm1 = 0, l_nm2 = 0;
        for (const auto& kw : kws) {
            for (int mode = 0; mode < 3; ++mode) {
                auto check_one = [&](const Alph& Ap, const Alph& Ac, const Alph& Ak, int pat_i, const string& fx_nm) {
                    l_cfg++;
                    int matched = -1, tot = 0;
                    bool ex = eval_ptak(C4, P4, eqs, L, Ap, Ac, Ak, mode, 2, matched, tot);
                    if (ex) {
                        l_exact++;
                        l_nm1++;
                        l_nm2++;
                        bool full24 = false;
                        double ic = decrypt_ptak_ic(C4, P4, L, Ap, Ac, Ak, mode, full24);
                        if (full24) l_full24++;
                        cout << "  [PTAK CRIB-PAIR EXACT] L=" << L << " kw=" << kw.name << " fx=" << fx_nm
                             << " pat=" << pat_nm[pat_i] << " mode=" << mode_nm[mode]
                             << " " << matched << "/" << tot << " dec97_IC=" << setprecision(5) << ic
                             << " full_24_cribs_match=" << (full24 ? "YES" : "NO") << "\n";
                    } else if (matched >= 0) {
                        int misses = tot - matched;
                        if (misses <= 1) l_nm1++;
                        if (misses <= 2) l_nm2++;
                    }
                };
                // Pattern 0: (KW, KW, KW) tested ONCE per KW
                check_one(kw, kw, kw, 0, "-");
                // Patterns 1..6 across 4 fixed alphabets
                for (const auto& fx : fixed_a) {
                    check_one(kw, fx, fx, 1, fx.name);
                    check_one(fx, kw, fx, 2, fx.name);
                    check_one(fx, fx, kw, 3, fx.name);
                    check_one(kw, kw, fx, 4, fx.name);
                    check_one(kw, fx, kw, 5, fx.name);
                    check_one(fx, kw, kw, 6, fx.name);
                }
            }
        }
        ptak_total_cfg += l_cfg;
        ptak_exact += l_exact;
        ptak_exact_full24 += l_full24;
        ptak_nm1 += l_nm1;
        ptak_nm2 += l_nm2;
        cout << "  PTAK L=" << setw(2) << L << " (tot=" << setw(2) << eqs.ptak_cnt[L]
             << "): configs=" << l_cfg
             << ", crib_exact(ok==tot)=" << l_exact
             << " (full24=" << l_full24 << ")"
             << ", ok>=tot-1=" << l_nm1
             << ", ok>=tot-2=" << l_nm2 << "\n";
    }
    cout << "  PTAK TOTAL (L=1..9): configs=" << ptak_total_cfg
         << ", crib_exact(ok==tot)=" << ptak_exact
         << " (full_24_cribs_match=" << ptak_exact_full24 << ")"
         << ", ok>=tot-1=" << ptak_nm1
         << ", ok>=tot-2=" << ptak_nm2 << "\n";
    return 0;
}
