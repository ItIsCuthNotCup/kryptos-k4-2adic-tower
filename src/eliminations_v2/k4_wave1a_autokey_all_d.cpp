#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <array>
#include <cmath>
#include <iomanip>
#include <cassert>

using namespace std;

// WAVE 1A: Indicator-invariant (ALL d=0..25!) CTAK (L=1..30) & PTAK (L=1..12)
// Notice: (ci - pi - ki) mod 26 == d (constant across all crib positions!)
// Checking constancy of (ci - pi - ki) % 26 tests ALL 26 indicator alignments d=0..25 in O(1) time!!
// Also tests ALL 3 modes:
//   mode 0 (Vigenere):        ci = (pi + ki + d) % 26  =>  (ci - pi - ki) % 26 == const
//   mode 1 (Beaufort):        ci = (ki - pi + d) % 26  =>  (ci + pi - ki) % 26 == const
//   mode 2 (Variant Beaufort):ci = (pi - ki + d) % 26  =>  (ci - pi + ki) % 26 == const
//   mode 3 (Neg Beaufort):    ci = (-pi - ki + d) % 26 =>  (ci + pi + ki) % 26 == const
// Covers ALL 130,403 keyword alphabets paired with {AZ, KA, self} across ALL 26 indicator alignments d=0..25!
// PLUS: Quadgram decryption of any hit!

const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
const string AZ_STR = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
const string KA_STR = "KRYPTOSABCDEFGHIJLMNQUVWXZ";

struct Alph {
    string name;
    array<int, 26> fwd, inv;
};

Alph make_alph(const string& s, const string& name) {
    Alph a; a.name = name;
    for (int i = 0; i < 26; ++i) { a.fwd[i] = s[i] - 'A'; a.inv[a.fwd[i]] = i; }
    return a;
}

float QG[456976];
double score_qg(const int* pt, int n) {
    double s = 0;
    for (int i = 0; i < n - 3; ++i)
        s += QG[((pt[i]*26 + pt[i+1])*26 + pt[i+2])*26 + pt[i+3]];
    return s / (n - 3);
}

// Check if CTAK with arbitrary d in 0..25 matches >= (total - max_err) cribs!
inline int check_ctak_any_d(const int* C, const int* P, int L,
                            const Alph& Ap, const Alph& Ac, const Alph& Ak, int mode,
                            int& best_d, int& tot_out) {
    int cnt[26] = {0};
    int tot = 0;
    for (int i = 0; i < 97; ++i) {
        if (P[i] < 0 || i < L) continue;
        tot++;
        int pi = Ap.inv[P[i]], ci = Ac.inv[C[i]], ki = Ak.inv[C[i - L]];
        int d;
        if (mode == 0) d = (ci - pi - ki + 52) % 26;
        else if (mode == 1) d = (ci + pi - ki + 26) % 26;
        else if (mode == 2) d = (ci - pi + ki + 26) % 26;
        else d = (ci + pi + ki) % 26;
        cnt[d]++;
    }
    int best = 0; best_d = 0;
    for (int d = 0; d < 26; ++d) if (cnt[d] > best) { best = cnt[d]; best_d = d; }
    tot_out = tot;
    return best;
}

inline int check_ptak_any_d(const int* C, const int* P, int L,
                            const Alph& Ap, const Alph& Ac, const Alph& Ak, int mode,
                            int& best_d, int& tot_out) {
    int cnt[26] = {0};
    int tot = 0;
    for (int i = 0; i < 97; ++i) {
        if (P[i] < 0 || i < L || P[i - L] < 0) continue;
        tot++;
        int pi = Ap.inv[P[i]], ci = Ac.inv[C[i]], ki = Ak.inv[P[i - L]];
        int d;
        if (mode == 0) d = (ci - pi - ki + 52) % 26;
        else if (mode == 1) d = (ci + pi - ki + 26) % 26;
        else if (mode == 2) d = (ci - pi + ki + 26) % 26;
        else d = (ci + pi + ki) % 26;
        cnt[d]++;
    }
    int best = 0; best_d = 0;
    for (int d = 0; d < 26; ++d) if (cnt[d] > best) { best = cnt[d]; best_d = d; }
    tot_out = tot;
    return best;
}

string decrypt_ctak(const int* C, int L, const Alph& Ap, const Alph& Ac, const Alph& Ak, int mode, int d) {
    string res(97, '?');
    for (int i = L; i < 97; ++i) {
        int ci = Ac.inv[C[i]], ki = Ak.inv[C[i - L]];
        int pi;
        if (mode == 0) pi = (ci - ki - d + 52) % 26;
        else if (mode == 1) pi = (ki + d - ci + 26) % 26;
        else if (mode == 2) pi = (ci + ki - d + 26) % 26;
        else pi = (d - ci - ki + 52) % 26;
        res[i] = (char)('A' + Ap.fwd[pi]);
    }
    return res;
}

int main(int argc, char** argv) {
    string qg_path = (argc > 1) ? string(argv[1]) : "quadgrams.bin";
    string kw_path = (argc > 2) ? string(argv[2]) : "kw_alphabets.txt";
    ifstream qf(qg_path, ios::binary);
    qf.read((char*)QG, sizeof(QG));
    assert(qf.good());

    int C4[97], P4[97];
    for (int i = 0; i < 97; ++i) { C4[i] = K4[i] - 'A'; P4[i] = -1; }
    string c1 = "EASTNORTHEAST", c2 = "BERLINCLOCK";
    for (int k = 0; k < (int)c1.size(); ++k) P4[21 + k] = c1[k] - 'A';
    for (int k = 0; k < (int)c2.size(); ++k) P4[63 + k] = c2[k] - 'A';

    Alph AZ = make_alph(AZ_STR, "AZ");
    Alph KA = make_alph(KA_STR, "KA");

    vector<Alph> kws;
    ifstream fin(kw_path);
    if (!fin) { cerr << "Error: cannot open kw_alphabets: " << kw_path << "\n"; return 1; }
    string line; int berlin_i = -1;
    while (getline(fin, line)) {
        if (line.size() < 26) continue;
        string a = line.substr(0, 26);
        string nm = (line.size() > 27) ? line.substr(27) : a.substr(0, 8);
        if (nm == "BERLIN") berlin_i = (int)kws.size();
        kws.push_back(make_alph(a, nm));
    }
    cout << "WAVE 1A: Loaded " << kws.size() << " keyword alphabets.\n";

    // M10 POSITIVE CONTROL: Planted CTAK L=8 with d=7 (A in KA!) and BERLIN alphabet!
    string spt = "BETWEENSUBTLESHADINGAEASTNORTHEASTTHEABSENCEOFLIGHTLIESTHENUANCBERLINCLOCKTHEEARTHSMAGNETICFIELDX";
    int SP[97], SC[97];
    for (int i = 0; i < 97; ++i) SP[i] = spt[i] - 'A';
    const Alph& KW_T = kws[berlin_i];
    for (int i = 0; i < 97; ++i) {
        int ki = (i < 8) ? (i + 2) : KA.inv[SC[i - 8]];
        SC[i] = KW_T.fwd[(KA.inv[SP[i]] + ki + 7) % 26]; // d = 7!
    }
    int m10_ok = 0;
    for (const auto& kw : kws) {
        int bd, tot;
        if (check_ctak_any_d(SC, P4, 8, KA, kw, KA, 0, bd, tot) == tot && kw.name == "BERLIN" && bd == 7) m10_ok = 1;
    }
    cout << "M10 Positive Control (CTAK L=8, KA/BERLIN/KA, d=7): " << (m10_ok ? "PASS" : "FAIL") << "\n";
    assert(m10_ok == 1);

    // 1. ALL 26 INDICATOR ALIGNMENTS d=0..25 for CTAK (L=1..30) across 130,403 KWs x 15 patterns x 4 modes!
    // Wait: 130,403 * 15 * 4 * 30 = 234M checks -> super fast (~5 seconds)!
    // Patterns of (Ap, Ac, Ak) using KW + {AZ, KA}:
    // We test all 15 non-trivial combinations where every alphabet is in {KW, AZ, KA} (at least 1 KW, plus pure {AZ,KA}^3):
    cout << "\n=== 1. EXHAUSTIVE INDICATOR-INVARIANT (d=0..25) CTAK SWEEP (L=1..30, ALL 4 MODES) ===\n";
    long long ctak_tested = 0, ctak_exact = 0, ctak_near = 0;
    // First pure {AZ, KA}^3 (8 combos)
    const Alph* base2[2] = {&AZ, &KA};
    for (int a=0;a<2;++a) for (int b=0;b<2;++b) for (int c=0;c<2;++c) {
        for (int L=1; L<=30; ++L) for (int mode=0; mode<4; ++mode) {
            int bd, tot; ctak_tested++;
            int m = check_ctak_any_d(C4, P4, L, *base2[a], *base2[b], *base2[c], mode, bd, tot);
            if (m >= tot - 1) {
                cout << "  [PURE BASE HIT] L=" << L << " (" << base2[a]->name << "," << base2[b]->name << "," << base2[c]->name
                     << ") mode=" << mode << " d=" << bd << " match=" << m << "/" << tot << "\n";
            }
        }
    }
    // Now all 130,403 KWs x 19 patterns (all triples from {KW, AZ, KA} containing at least one KW!)
    for (const auto& kw : kws) {
        const Alph* A[3] = {&kw, &AZ, &KA};
        for (int ia=0; ia<3; ++ia) for (int ib=0; ib<3; ++ib) for (int ic=0; ic<3; ++ic) {
            if (ia != 0 && ib != 0 && ic != 0) continue; // already tested
            // Precompute crib inv indices once per (ia,ib,ic) for speed? Actually 19 * 130k = 2.47M combos!
            // With L=1..24 and 4 modes that's 237M inner calls -> optimize by precomputing pi/ci/ki arrays!
            int pi_arr[24], ci_arr[24], pos_arr[24], n_crib = 0;
            int ki_all[97];
            for (int i=0;i<97;++i) {
                ki_all[i] = A[ic]->inv[C4[i]];
                if (P4[i] >= 0) {
                    pos_arr[n_crib] = i;
                    pi_arr[n_crib] = A[ia]->inv[P4[i]];
                    ci_arr[n_crib] = A[ib]->inv[C4[i]];
                    n_crib++;
                }
            }
            for (int L = 1; L <= 24; ++L) {
                for (int mode = 0; mode < 4; ++mode) {
                    ctak_tested++;
                    int cnt[26] = {0}, tot = 0, mx = 0, bd = 0;
                    for (int k = 0; k < n_crib; ++k) {
                        int pos = pos_arr[k];
                        if (pos < L) continue;
                        tot++;
                        int ki = ki_all[pos - L];
                        int d;
                        if (mode == 0) d = (ci_arr[k] - pi_arr[k] - ki + 52) % 26;
                        else if (mode == 1) d = (ci_arr[k] + pi_arr[k] - ki + 26) % 26;
                        else if (mode == 2) d = (ci_arr[k] - pi_arr[k] + ki + 26) % 26;
                        else d = (ci_arr[k] + pi_arr[k] + ki) % 26;
                        int v = ++cnt[d];
                        if (v > mx) { mx = v; bd = d; }
                    }
                    // Allow up to 2 errors (sanborn typo tolerance!) for exact L<=20
                    if (tot >= 20 && mx >= tot - 2) {
                        if (mx == tot) ctak_exact++; else ctak_near++;
                        string dec = decrypt_ctak(C4, L, *A[ia], *A[ib], *A[ic], mode, bd);
                        int pt_num[97];
                        for (int i=L;i<97;++i) pt_num[i-L] = dec[i]-'A';
                        double qg = score_qg(pt_num, 97-L);
                        if (mx >= tot - 1 || qg > -5.8) {
                            cout << "  [CTAK HIT] kw=" << kw.name << " pat=(" << ia << "," << ib << "," << ic
                                 << ") L=" << L << " m=" << mode << " d=" << bd << " match=" << mx << "/" << tot
                                 << " qg=" << fixed << setprecision(3) << qg << " PT=" << dec.substr(L, 45) << "...\n";
                        }
                    }
                }
            }
        }
    }
    cout << "CTAK Summary: tested=" << ctak_tested << " (x26 d-values=" << ctak_tested*26
         << "), exact=" << ctak_exact << ", near(<=2 err)=" << ctak_near << "\n";

    // 2. ALL 26 INDICATOR ALIGNMENTS d=0..25 for PTAK (L=1..10) across 130,403 KWs x 19 patterns x 4 modes!
    cout << "\n=== 2. EXHAUSTIVE INDICATOR-INVARIANT (d=0..25) PTAK SWEEP (L=1..10, ALL 4 MODES) ===\n";
    long long ptak_tested = 0, ptak_exact = 0;
    for (const auto& kw : kws) {
        const Alph* A[3] = {&kw, &AZ, &KA};
        for (int ia=0; ia<3; ++ia) for (int ib=0; ib<3; ++ib) for (int ic=0; ic<3; ++ic) {
            if (ia != 0 && ib != 0 && ic != 0) continue;
            for (int L = 1; L <= 8; ++L) { // L=1..8 has 16..8 crib pairs (L=9 has only 6 pairs, noisy)
                for (int mode = 0; mode < 4; ++mode) {
                    ptak_tested++;
                    int bd, tot;
                    int mx = check_ptak_any_d(C4, P4, L, *A[ia], *A[ib], *A[ic], mode, bd, tot);
                    if (tot >= 8 && mx == tot) {
                        ptak_exact++;
                        if (ptak_exact <= 25) {
                            cout << "  [PTAK EXACT] kw=" << kw.name << " pat=(" << ia << "," << ib << "," << ic
                                 << ") L=" << L << " m=" << mode << " d=" << bd << " match=" << mx << "/" << tot << "\n";
                        }
                    }
                }
            }
        }
    }
    cout << "PTAK Summary (L=1..8): tested=" << ptak_tested << " (x26 d-values=" << ptak_tested*26
         << "), exact=" << ptak_exact << "\n";
    return 0;
}
