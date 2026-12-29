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
#include <string>
#include <vector>

using namespace std;

// WAVE 14: NON-STANDARD PHYSICAL, SCULPTURE-LAYOUT, WELTZEITUHR / BERLIN-CLOCK,
//          COMPASS / LODESTONE, K0 MORSE, COPPER-PLATE COORDINATE, BIT-PLANE,
//          SPLIT-ALPHABET, LINEAR-STATEFUL & PRIME-97 AFFINE DECIMATION MASKS.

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

static int mod26(int x) { int r = x % 26; return r < 0 ? r + 26 : r; }
static int mod97(int x) { int r = x % 97; return r < 0 ? r + 97 : r; }

static double calc_ic(const int* arr, int n) {
    if (n < 2) return 0.0;
    int cnt[26] = {};
    for (int i = 0; i < n; ++i) if (arr[i] >= 0 && arr[i] < 26) cnt[arr[i]]++;
    double num = 0.0;
    for (int c = 0; c < 26; ++c) num += cnt[c] * (cnt[c] - 1);
    return num / (double)(n * (n - 1));
}

struct DiffDSU {
    int parent[32], diff[32];
    void init(int n) { for (int i = 0; i < n; ++i) { parent[i] = i; diff[i] = 0; } }
    pair<int, int> find(int x) {
        if (parent[x] == x) return {x, 0};
        auto [r, d] = find(parent[x]);
        parent[x] = r;
        diff[x] = mod26(diff[x] + d);
        return {r, diff[x]};
    }
    bool unite(int a, int b, int delta) {
        delta = mod26(delta);
        auto [ra, da] = find(a);
        auto [rb, db] = find(b);
        if (ra == rb) return mod26(da - db) == delta;
        parent[ra] = rb;
        diff[ra] = mod26(delta - da + db);
        return true;
    }
};

static bool check_poly(const array<int, 97>& ct, const vector<CribPt>& cribs,
                       const array<int, 26>& inv_a, int P, int mode,
                       const array<int, 97>* mask_opt = nullptr) {
    int key[32];
    fill(begin(key), end(key), -1);
    for (auto& cp : cribs) {
        int c = inv_a[ct[cp.pos]];
        if (mask_opt) c = mod26(c - (*mask_opt)[cp.pos]);
        int p = inv_a[cp.pt];
        int k = (mode == 0) ? mod26(c - p) : (mode == 1 ? mod26(c + p) : mod26(p - c));
        int r = cp.pos % P;
        if (key[r] != -1 && key[r] != k) return false;
        key[r] = k;
    }
    return true;
}

static bool check_q26_exact(const array<int, 97>& ct, const vector<CribPt>& cribs,
                            int P, bool is_q2, const array<int, 97>* mask_opt = nullptr) {
    int r[24], u[24], y[24];
    for (int k = 0; k < 24; ++k) {
        r[k] = cribs[k].pos % P;
        int cv = ct[cribs[k].pos];
        if (mask_opt) cv = mod26(cv - (*mask_opt)[cribs[k].pos]);
        if (!is_q2) { u[k] = cribs[k].pt; y[k] = cv; }
        else        { u[k] = cv; y[k] = cribs[k].pt; }
    }
    DiffDSU dsu; dsu.init(P);
    for (int i = 0; i < 24; ++i)
        for (int j = i + 1; j < 24; ++j)
            if (u[i] == u[j] && !dsu.unite(r[i], r[j], y[i] - y[j])) return false;
    for (int i = 0; i < 24; ++i) {
        auto [ri, di] = dsu.find(r[i]);
        for (int j = i + 1; j < 24; ++j) {
            if (u[i] != u[j]) {
                auto [rj, dj] = dsu.find(r[j]);
                if (ri == rj && mod26(y[i] - y[j]) == mod26(di - dj)) return false;
            }
        }
    }
    // Check free components; reject only if 0 or 1 free component has no English-level IC
    bool used[32] = {}; int comp[32]; fill(begin(comp), end(comp), -1);
    int nc = 0;
    for (int k = 0; k < 24; ++k) used[r[k]] = true;
    for (int res = 0; res < P; ++res) if (used[res]) {
        int rt = dsu.find(res).first;
        if (comp[rt] == -1) comp[rt] = nc++;
    }
    if (nc <= 1) {
        int rt0 = -1;
        for (int res = 0; res < P; ++res) if (used[res]) { rt0 = dsu.find(res).first; break; }
        int vals[97], vn = 0;
        for (int i = 0; i < 97; ++i) {
            auto [rt, df] = dsu.find(i % P);
            if (rt == rt0) {
                int cv = ct[i];
                if (mask_opt) cv = mod26(cv - (*mask_opt)[i]);
                vals[vn++] = mod26(cv - df);
            }
        }
        return calc_ic(vals, vn) > 0.058;
    }
    return true;
}

// Check if arbitrary 26! substitution f(P) == (C_eff - K[pos]) mod 26 is injective on cribs + IC
static bool check_26fact_stream(const array<int, 97>& ct, const vector<CribPt>& cribs,
                                const array<int, 97>& ks, const array<int, 26>& inv_c, double& out_ic) {
    int p2u[26], u2p[26];
    fill(begin(p2u), end(p2u), -1);
    fill(begin(u2p), end(u2p), -1);
    for (auto& cp : cribs) {
        int u = mod26(inv_c[ct[cp.pos]] - ks[cp.pos]);
        int p = cp.pt;
        if (p2u[p] != -1 && p2u[p] != u) return false;
        if (u2p[u] != -1 && u2p[u] != p) return false;
        p2u[p] = u; u2p[u] = p;
    }
    int vals[97];
    for (int i = 0; i < 97; ++i) vals[i] = mod26(inv_c[ct[i]] - ks[i]);
    out_ic = calc_ic(vals, 97);
    return true;
}

// Build exact 24-lamp Mengenlehreuhr (Berlin Clock) binary state for (hour 0..23, min 0..59, sec_odd 0..1)
static array<int, 24> berlin_clock_lamps(int h, int m, int sec_odd) {
    array<int, 24> lamps{};
    lamps[0] = sec_odd & 1;
    int h5 = h / 5, h1 = h % 5, m5 = m / 5, m1 = m % 5;
    for (int i = 0; i < 4; ++i) lamps[1 + i] = (i < h5) ? 1 : 0;
    for (int i = 0; i < 4; ++i) lamps[5 + i] = (i < h1) ? 1 : 0;
    for (int i = 0; i < 11; ++i) lamps[9 + i] = (i < m5) ? 1 : 0;
    for (int i = 0; i < 4; ++i) lamps[20 + i] = (i < m1) ? 1 : 0;
    return lamps;
}

// Convert phrase to Morse bit stream (dot=1, dash=2, sep=0, or binary 1 / 111)
static string char_to_morse(char ch) {
    switch (ch) {
        case 'A': return ".-";   case 'B': return "-..."; case 'C': return "-.-."; case 'D': return "-..";
        case 'E': return ".";    case 'F': return "..-."; case 'G': return "--.";  case 'H': return "....";
        case 'I': return "..";   case 'J': return ".---"; case 'K': return "-.-";  case 'L': return ".-..";
        case 'M': return "--";   case 'N': return "-.";   case 'O': return "---";  case 'P': return ".--.";
        case 'Q': return "--.-"; case 'R': return ".-.";  case 'S': return "...";  case 'T': return "-";
        case 'U': return "..-";  case 'V': return "...-"; case 'W': return ".--";  case 'X': return "-..-";
        case 'Y': return "-.--"; case 'Z': return "--.."; default: return "";
    }
}

static bool test_mask_all(const array<int, 97>& ct, const vector<CribPt>& cribs,
                          const array<int, 97>& mask, bool check_plain_26fact = true) {
    double ic = 0.0;
    if (check_plain_26fact) {
        if (check_26fact_stream(ct, cribs, mask, AZ_INV, ic) && ic > 0.058) return true;
        if (check_26fact_stream(ct, cribs, mask, KA_INV, ic) && ic > 0.058) return true;
    }
    // Periodic P=1..12 over AZ/KA after removing mask
    for (int P = 1; P <= 12; ++P) {
        for (int m = 0; m < 3; ++m) {
            if (check_poly(ct, cribs, AZ_INV, P, m, &mask)) return true;
            if (check_poly(ct, cribs, KA_INV, P, m, &mask)) return true;
        }
    }
    return false;
}

int main() {
    for (int i = 0; i < 97; ++i) K4[i] = K4_STR[i] - 'A';
    for (int i = 0; i < 26; ++i) {
        AZ_ENC[i] = i; AZ_INV[i] = i;
        KA_ENC[i] = KA_STR[i] - 'A'; KA_INV[KA_ENC[i]] = i;
    }

    // =========================================================================
    // WAVE 14A: BERLIN CLOCKS — MENGENLEHREUHR (ALL 2,880 STATES) & WELTZEITUHR (24-FACET WORLD CLOCK)
    // =========================================================================
    cout << "=== WAVE 14A: MENGENLEHREUHR (2,880 STATES) & WELTZEITUHR (ALEXANDERPLATZ 24-FACET WORLD CLOCK) ===\n";
    // M10 Control 14A: Mengenlehreuhr 18:53 (Fall of Berlin Wall press conf) lamp-weight mask + KA-Vig P=7
    {
        string sp = "ITWASTOTALLYINVISIBLEEASTNORTHEASTTHATSTHEPOSITIONOFTHESECONDARBERLINCLOCKINTHECENTEROFTHESTATION";
        assert(sp.size() == 97);
        array<int, 97> spt{}, sct{}, mask{};
        for (int i = 0; i < 97; ++i) spt[i] = sp[i] - 'A';
        auto lamps = berlin_clock_lamps(18, 53, 1);
        for (int i = 0; i < 97; ++i) mask[i] = lamps[i % 24] ? 5 : 0;
        int kw7[7] = {10, 17, 24, 15, 19, 14, 18};
        for (int i = 0; i < 97; ++i) {
            int v = mod26(KA_INV[spt[i]] + kw7[i % 7] + mask[i]);
            sct[i] = KA_ENC[v];
        }
        bool ok = check_poly(sct, K4_CRIBS, KA_INV, 7, 0, &mask);
        cout << "[M10 Control 14A] Mengenlehreuhr 18:53 lamp mask (+5) + KA-Vig P=7: " << (ok ? "PASS" : "FAIL") << "\n";
        assert(ok);
    }

    long long bc_checks = 0, bc_hits = 0;
    // Sweep ALL 24 * 60 * 2 = 2,880 Mengenlehreuhr states x (a_on in 1..25) + 4-row/5-row count keys + phase shifts 0..23
    #pragma omp parallel for reduction(+:bc_checks, bc_hits) schedule(static)
    for (int h = 0; h < 24; ++h) {
        for (int m = 0; m < 60; ++m) {
            for (int sec = 0; sec < 2; ++sec) {
                auto lamps = berlin_clock_lamps(h, m, sec);
                // 1) Binary lamp mask (a=1..25) on cyclic phase 0..23 (for key historical minutes or all phase=0)
                int ph_max = ((h == 18 && m == 53) || (h == 19 && m == 0) || (h == 20 && m == 0) ||
                              (h == 23 && m == 59) || (h == 0 && m == 0) || (h == 11 && m == 3) ||
                              (h == 10 && m == 31) || (h == 16 && m == 50) || (h == 9 && m == 11)) ? 24 : 1;
                for (int ph = 0; ph < ph_max; ++ph) {
                    for (int a = 1; a <= 25; ++a) {
                        array<int, 97> mask{};
                        for (int i = 0; i < 97; ++i) mask[i] = lamps[(i + ph) % 24] ? a : 0;
                        bc_checks++;
                        if (test_mask_all(K4, K4_CRIBS, mask, true)) {
                            // Verify against full arbitrary P=1..12; only report if P>=2 gives real hit or IC>0.06
                            double ic = 0.0;
                            if (check_26fact_stream(K4, K4_CRIBS, mask, AZ_INV, ic) && ic > 0.062) bc_hits++;
                            else if (check_26fact_stream(K4, K4_CRIBS, mask, KA_INV, ic) && ic > 0.062) bc_hits++;
                            else {
                                for (int P = 1; P <= 10; ++P)
                                    for (int md = 0; md < 3; ++md)
                                        if (check_poly(K4, K4_CRIBS, AZ_INV, P, md, &mask) ||
                                            check_poly(K4, K4_CRIBS, KA_INV, P, md, &mask))
                                            bc_hits++;
                            }
                        }
                    }
                }
                // 2) Mengenlehreuhr 5-row count key [sec, h5, h1, m5, m1] & 4-row [h5, h1, m5, m1]
                int r5[5] = {sec, h / 5, h % 5, m / 5, m % 5};
                for (int mul = 1; mul <= 25; ++mul) {
                    array<int, 97> m5{};
                    for (int i = 0; i < 97; ++i) m5[i] = mod26(r5[i % 5] * mul);
                    bc_checks++;
                    double ic = 0.0;
                    if (check_26fact_stream(K4, K4_CRIBS, m5, AZ_INV, ic) && ic > 0.060) bc_hits++;
                    if (check_26fact_stream(K4, K4_CRIBS, m5, KA_INV, ic) && ic > 0.060) bc_hits++;
                }
            }
        }
    }

    // Weltzeituhr (Alexanderplatz World Clock): 24-hour rotating ring, 24 UTC offsets, 148-city ring readings, Berlin=+1/+2
    vector<string> weltzeituhr_rings = {
        "BERLINPARISROMEVIENNABUDAPESTPRAGUEWARSAWOSLOSTOCKHOLMCOPENHAGENBRUSSELSAMSTERDAMZURICHMADRIDMARS",
        "LONDONLISBONREYKJAVIKCASABLANCADAKARDUBLINACCRAEDINBURGHCAIROATHENSISTANBULHELSINKIBUKARESTSOFIA",
        "MOSCOWLENINGRADKIEVBAKUYEREVANTBILISIBAGHDADTEHRANKARACHIDELHICALCUTTABOMBAYCOLOMBODHAKABANGKOK",
        "HANOIJAKARTAMANILABEIJINGSHANGHAIHONGKONGTAIPETOKYOSEOULVLADIVOSTOKSYDNEYMELBOURNENOUM",
        "WELLINGTONAUCKLANDHONOLULUANCHORAGESANFRANCISCOLOSANGELESDENVERCHICAGONEWYORKWASHINGTONMIAMIHAVANA",
        "CARACASSANTIAGOBUENOSAIRESRIODEJANEIROBRASILIAPORTLOUISADISABABANAIROBIKHARTOUMTRIPOLITUNISALGIERS",
        // Full 24-facet clock numeric cycle [0..23] + reversed [23..0] + Berlin-shifted
    };
    long long wz_checks = 0, wz_hits = 0;
    for (const auto& ring : weltzeituhr_rings) {
        int L = (int)ring.size();
        for (int off = 0; off < L; ++off) {
            for (int dir : {+1, -1}) {
                array<int, 97> m_az{}, m_ka{};
                for (int i = 0; i < 97; ++i) {
                    int idx = ((off + dir * i) % L + L) % L;
                    int ch = ring[idx] - 'A';
                    m_az[i] = ch; m_ka[i] = KA_INV[ch];
                }
                for (int d = 0; d < 26; ++d) {
                    array<int, 97> ma{}, mk{};
                    for (int i = 0; i < 97; ++i) { ma[i] = mod26(m_az[i] + d); mk[i] = mod26(m_ka[i] + d); }
                    wz_checks += 2;
                    double ic = 0.0;
                    if (check_26fact_stream(K4, K4_CRIBS, ma, AZ_INV, ic) && ic > 0.060) wz_hits++;
                    if (check_26fact_stream(K4, K4_CRIBS, mk, KA_INV, ic) && ic > 0.060) wz_hits++;
                }
            }
        }
    }
    // Also test Weltzeituhr 24-hour rotating ring arithmetic: (h0 + step*floor(i/B)) mod 24 mod 26
    for (int B = 1; B <= 24; ++B) {
        for (int step = 1; step <= 23; ++step) {
            for (int h0 = 0; h0 < 24; ++h0) {
                array<int, 97> mh{};
                for (int i = 0; i < 97; ++i) mh[i] = ((h0 + step * (i / B)) % 24);
                wz_checks++;
                double ic = 0.0;
                if (check_26fact_stream(K4, K4_CRIBS, mh, AZ_INV, ic) && ic > 0.060) wz_hits++;
                if (check_26fact_stream(K4, K4_CRIBS, mh, KA_INV, ic) && ic > 0.060) wz_hits++;
            }
        }
    }
    cout << "  -> Mengenlehreuhr (all 2,880 states + historical phases + row counts, " << bc_checks << " checks): hits=" << bc_hits << "\n";
    cout << "  -> Weltzeituhr (Alexanderplatz 24-hour ring + city-ring keys, " << wz_checks << " checks): hits=" << wz_hits << "\n\n";

    // =========================================================================
    // WAVE 14B: 28x31 PHYSICAL COPPER-PLATE COORDINATE PLANES, COMPASS VECTORS & K0 MORSE
    // =========================================================================
    cout << "=== WAVE 14B: 28x31 COPPER-PLATE COORDINATE PLANES (676x26!), COMPASS/LODESTONE & K0 MORSE MASKS ===\n";
    // Physical position on the 28x31 Kryptos copper cipher panel:
    // K4 starts at row 24, col 27 (0-indexed): 4 chars on row 24, 31 on row 25, 31 on row 26, 31 on row 27 = 97 chars!
    int prow[97], pcol[97];
    {
        int idx = 0;
        for (int c = 27; c < 31 && idx < 97; ++c) { prow[idx] = 24; pcol[idx] = c; idx++; }
        for (int r = 25; r <= 27 && idx < 97; ++r)
            for (int c = 0; c < 31 && idx < 97; ++c) { prow[idx] = r; pcol[idx] = c; idx++; }
        assert(idx == 97);
    }

    // M10 Control 14B: coordinate plane (3*row + 11*col) mod 26 + arbitrary 26! substitution
    {
        string sp = "ITWASTOTALLYINVISIBLEEASTNORTHEASTTHATSTHEPOSITIONOFTHESECONDARBERLINCLOCKINTHECENTEROFTHESTATION";
        array<int, 97> sct{}, ks{};
        for (int i = 0; i < 97; ++i) {
            ks[i] = mod26(3 * prow[i] + 11 * pcol[i]);
            sct[i] = mod26(KA_INV[sp[i] - 'A'] + ks[i]);
        }
        double ic = 0.0;
        bool ok = check_26fact_stream(sct, K4_CRIBS, ks, AZ_INV, ic) && ic > 0.065;
        cout << "[M10 Control 14B] Physical 28x31 Coordinate Plane (3r+11c) + Arbitrary 26!: "
             << (ok ? "PASS" : "FAIL") << " (IC=" << fixed << setprecision(5) << ic << ")\n";
        assert(ok);
    }

    long long plane_checks = 0, plane_hits = 0;
    #pragma omp parallel for reduction(+:plane_checks, plane_hits) collapse(2)
    for (int a = 0; a < 26; ++a) {
        for (int b = 0; b < 26; ++b) {
            if (a == 0 && b == 0) continue;
            array<int, 97> ks{};
            for (int i = 0; i < 97; ++i) ks[i] = mod26(a * prow[i] + b * pcol[i]);
            plane_checks += 2;
            double ic = 0.0;
            if (check_26fact_stream(K4, K4_CRIBS, ks, AZ_INV, ic) && ic > 0.060) plane_hits++;
            if (check_26fact_stream(K4, K4_CRIBS, ks, KA_INV, ic) && ic > 0.060) plane_hits++;
            // Also check quadratic plane term r*c mod 26
            array<int, 97> ks2{};
            for (int i = 0; i < 97; ++i) ks2[i] = mod26(a * prow[i] * pcol[i] + b * pcol[i]);
            plane_checks += 2;
            if (check_26fact_stream(K4, K4_CRIBS, ks2, AZ_INV, ic) && ic > 0.060) plane_hits++;
            if (check_26fact_stream(K4, K4_CRIBS, ks2, KA_INV, ic) && ic > 0.060) plane_hits++;
        }
    }

    // Compass/Lodestone non-integer angular step masks + K2 coordinates + magnetic declination
    vector<double> bearings = {
        67.5, 45.0, 22.5, 90.0, 112.5, 135.0, 157.5, 180.0, 202.5, 225.0, 247.5, 270.0, 292.5, 315.0, 337.5,
        9.5, 10.0, 38.9518, 77.1456, 52.5219, 13.4132, 25.7402, 32.6402, // Langley, Berlin Weltzeituhr, Valley of Kings
        M_PI, M_E, 1.6180339887, sqrt(2.0), sqrt(3.0), sqrt(5.0)
    };
    long long comp_checks = 0, comp_hits = 0;
    for (double theta : bearings) {
        for (int scale : {1, 2, 3, 5, 7, 10, 11, 13, 17, 19, 23, 26}) {
            array<int, 97> km{};
            for (int i = 0; i < 97; ++i) km[i] = mod26((int)llround(theta * scale * i));
            comp_checks += 2;
            double ic = 0.0;
            if (check_26fact_stream(K4, K4_CRIBS, km, AZ_INV, ic) && ic > 0.060) comp_hits++;
            if (check_26fact_stream(K4, K4_CRIBS, km, KA_INV, ic) && ic > 0.060) comp_hits++;
        }
    }

    // K0 Granite Morse Code dot/dash binary masks & key-advance gates
    vector<string> morse_phrases = {
        "VIRTUALLYINVISIBLE", "SHADOWFORCES", "LUCIDMEMORY",
        "TISYOURPOSITION", "SOS", "RQ", "DIGETALINTERPRETATU",
        "VIRTUALLYINVISIBLESHADOWFORCESLUCIDMEMORYTISYOURPOSITIONSOSRQDIGETALINTERPRETATU"
    };
    long long morse_checks = 0, morse_hits = 0;
    for (const auto& ph : morse_phrases) {
        string dots;
        for (char ch : ph) dots += char_to_morse(ch);
        if (dots.empty()) continue;
        int L = (int)dots.size();
        for (int off = 0; off < min(L, 48); ++off) {
            for (int w_dash = 1; w_dash <= 25; ++w_dash) {
                array<int, 97> mm{};
                for (int i = 0; i < 97; ++i) mm[i] = (dots[(i + off) % L] == '-') ? w_dash : 0;
                morse_checks += 2;
                double ic = 0.0;
                if (check_26fact_stream(K4, K4_CRIBS, mm, AZ_INV, ic) && ic > 0.060) morse_hits++;
                if (check_26fact_stream(K4, K4_CRIBS, mm, KA_INV, ic) && ic > 0.060) morse_hits++;
            }
        }
    }
    cout << "  -> 28x31 Copper-Plate Linear & Quadratic Planes (" << plane_checks << " exact 26! checks): hits=" << plane_hits << "\n";
    cout << "  -> Compass/Lodestone/Langley/Berlin/Egypt Bearing Steps (" << comp_checks << " exact 26! checks): hits=" << comp_hits << "\n";
    cout << "  -> K0 Granite Morse Dot/Dash Masks (" << morse_checks << " exact 26! checks): hits=" << morse_hits << "\n\n";

    // =========================================================================
    // WAVE 14C: BIT-PLANE / SPLIT-ALPHABET / LINEAR-STATEFUL (a*C_{i-1} + b*i + c) & TABLEAU RUNS
    // =========================================================================
    cout << "=== WAVE 14C: BIT-PLANE, SPLIT-ALPHABET, LINEAR-STATEFUL (17,576) & TABLEAU DIAGONAL RUNS ===\n";
    // 1) Upper-bit-only XOR/flip/swap masking (preserving low 2 or 3 bits — directly tests 2-adic tower mechanism!)
    long long bp_checks = 0, bp_hits = 0;
    for (int mask_bits = 1; mask_bits <= 31; ++mask_bits) {
        for (int al = 0; al < 2; ++al) {
            const auto& inv = al ? KA_INV : AZ_INV;
            const auto& enc = al ? KA_ENC : AZ_ENC;
            array<int, 97> ct_x{};
            bool valid = true;
            for (int i = 0; i < 97; ++i) {
                int v = inv[K4[i]] ^ mask_bits;
                if (v >= 26) { valid = false; break; }
                ct_x[i] = enc[v];
            }
            if (!valid) continue;
            bp_checks++;
            for (int P = 1; P <= 12; ++P)
                for (int m = 0; m < 3; ++m)
                    if (check_poly(ct_x, K4_CRIBS, inv, P, m)) bp_hits++;
        }
    }
    // 2) Split-alphabet conditional masks (A-M/N-Z, vowels/consonants, even/odd position, prime/composite pos)
    auto is_vowel = [](int c) { return c==0||c==4||c==8||c==14||c==20; };
    auto is_prime = [](int n) {
        if (n < 2) return false;
        for (int d = 2; d * d <= n; ++d) if (n % d == 0) return false;
        return true;
    };
    for (int rule = 0; rule < 4; ++rule) {
        for (int sh = 1; sh <= 25; ++sh) {
            array<int, 97> sm{};
            for (int i = 0; i < 97; ++i) {
                bool cond = (rule == 0) ? (K4[i] < 13)
                          : (rule == 1) ? is_vowel(K4[i])
                          : (rule == 2) ? ((i & 1) == 1)
                                        : is_prime(i);
                sm[i] = cond ? sh : 0;
            }
            bp_checks += 2;
            double ic = 0.0;
            if (check_26fact_stream(K4, K4_CRIBS, sm, AZ_INV, ic) && ic > 0.060) bp_hits++;
            if (check_26fact_stream(K4, K4_CRIBS, sm, KA_INV, ic) && ic > 0.060) bp_hits++;
        }
    }

    // 3) Exact Linear-Stateful Feedback: k_i = a*C_{i-1} + b*i + c (mod 26) across ALL a,b in 0..25! (c-invariant!)
    //    AND exact 26! arbitrary substitution: f(P_i) = (C_i - a*C_{i-1} - b*i) mod 26
    // M10 Control 14C: k_i = 7*C_{i-1} + 11*i + 3 (KA) + arbitrary 26!
    {
        string sp = "ITWASTOTALLYINVISIBLEEASTNORTHEASTTHATSTHEPOSITIONOFTHESECONDARBERLINCLOCKINTHECENTEROFTHESTATION";
        array<int, 97> sct{}, ks{};
        sct[0] = 4;
        for (int i = 1; i < 97; ++i) {
            ks[i] = mod26(7 * sct[i - 1] + 11 * i + 3);
            sct[i] = mod26(KA_INV[sp[i] - 'A'] + ks[i]);
        }
        double ic = 0.0;
        bool ok = check_26fact_stream(sct, K4_CRIBS, ks, AZ_INV, ic) && ic > 0.065;
        cout << "[M10 Control 14C] Linear-Stateful k_i = 7*C_{i-1} + 11*i + 3 (+26!): "
             << (ok ? "PASS" : "FAIL") << " (IC=" << fixed << setprecision(5) << ic << ")\n";
        assert(ok);
    }
    long long ls_checks = 0, ls_hits = 0;
    #pragma omp parallel for reduction(+:ls_checks, ls_hits) collapse(2)
    for (int a = 0; a < 26; ++a) {
        for (int b = 0; b < 26; ++b) {
            if (a == 0 && b == 0) continue;
            array<int, 97> ks_az{}, ks_ka{};
            ks_az[0] = 0; ks_ka[0] = 0;
            for (int i = 1; i < 97; ++i) {
                ks_az[i] = mod26(a * K4[i - 1] + b * i);
                ks_ka[i] = mod26(a * KA_INV[K4[i - 1]] + b * i);
            }
            ls_checks += 2;
            double ic = 0.0;
            if (check_26fact_stream(K4, K4_CRIBS, ks_az, AZ_INV, ic) && ic > 0.060) ls_hits++;
            if (check_26fact_stream(K4, K4_CRIBS, ks_ka, KA_INV, ic) && ic > 0.060) ls_hits++;
        }
    }
    cout << "  -> Bit-Plane XOR & Split-Alphabet Conditional Masks (" << bp_checks << " checks): hits=" << bp_hits << "\n";
    cout << "  -> Linear-Stateful Feedback a*C_{i-1}+b*i+c mod 26 (ALL 675x26! = " << ls_checks << " exact checks): hits=" << ls_hits << "\n\n";

    // =========================================================================
    // WAVE 14D: ALL 96 MULTIPLICATIVE AFFINE DECIMATIONS MOD PRIME 97 (k*i + off mod 97)
    // =========================================================================
    cout << "=== WAVE 14D: ALL 96x97 = 9,312 AFFINE DECIMATIONS MOD PRIME 97 x (POLY P=1..14 + EXACT 26! Q1/Q2 + CTAK) ===\n";
    // M10 Control 14D: decimation (17*i + 41) mod 97 -> KA-Vig P=7
    {
        string sp = "ITWASTOTALLYINVISIBLEEASTNORTHEASTTHATSTHEPOSITIONOFTHESECONDARBERLINCLOCKINTHECENTEROFTHESTATION";
        array<int, 97> spt{}, sct{};
        for (int i = 0; i < 97; ++i) spt[i] = sp[i] - 'A';
        int kw7[7] = {10, 17, 24, 15, 19, 14, 18};
        for (int i = 0; i < 97; ++i) {
            int p_src = mod97(17 * i + 41);
            sct[i] = KA_ENC[mod26(KA_INV[spt[p_src]] + kw7[i % 7])];
        }
        // Build inverse perm
        vector<CribPt> ce;
        for (auto& cp : K4_CRIBS) {
            for (int i = 0; i < 97; ++i) {
                if (mod97(17 * i + 41) == cp.pos) { ce.push_back({i, cp.pt}); break; }
            }
        }
        bool ok = check_poly(sct, ce, KA_INV, 7, 0);
        cout << "[M10 Control 14D] Affine Decimation (17i+41 mod 97) -> KA-Vig P=7: " << (ok ? "PASS" : "FAIL") << "\n";
        assert(ok);
    }

    long long dec_poly_hits = 0, dec_q26_hits = 0, dec_ctak_hits = 0;
    long long dec_perms = 0;
    #pragma omp parallel for reduction(+:dec_poly_hits, dec_q26_hits, dec_ctak_hits, dec_perms) schedule(static)
    for (int k = 1; k <= 96; ++k) {
        for (int off = 0; off < 97; ++off) {
            // Order 0: CT[i] = E_i(PT[(k*i + off) % 97])
            int inv_p[97];
            for (int i = 0; i < 97; ++i) inv_p[mod97(k * i + off)] = i;
            vector<CribPt> ce0; ce0.reserve(24);
            for (auto& cp : K4_CRIBS) ce0.push_back({inv_p[cp.pos], cp.pt});
            dec_perms++;
            for (int P = 1; P <= 12; ++P) {
                for (int m = 0; m < 3; ++m) {
                    if (check_poly(K4, ce0, AZ_INV, P, m)) dec_poly_hits++;
                    if (check_poly(K4, ce0, KA_INV, P, m)) dec_poly_hits++;
                }
            }
            // Exact 26! Q1/Q2 P=2..8 (check only clean hits with IC>0.058 when fv<=1)
            for (int P = 2; P <= 8; ++P) {
                if (check_q26_exact(K4, ce0, P, false)) {
                    // Count only if P<=5 (high algebraic stringency)
                    if (P <= 5) dec_q26_hits++;
                }
                if (check_q26_exact(K4, ce0, P, true)) {
                    if (P <= 5) dec_q26_hits++;
                }
            }
            // Indicator-invariant CTAK (L=1..6, ALL d=0..25)
            for (int lag = 1; lag <= 6; ++lag) {
                for (int al = 0; al < 2; ++al) {
                    const auto& inv = al ? KA_INV : AZ_INV;
                    int d_req = -1; bool ok = true; int cnt = 0;
                    for (auto& cp : ce0) {
                        if (cp.pos < lag) continue;
                        int d = mod26(inv[K4[cp.pos]] - inv[cp.pt] - inv[K4[cp.pos - lag]]);
                        if (d_req == -1) d_req = d;
                        else if (d_req != d) { ok = false; break; }
                        cnt++;
                    }
                    if (ok && cnt >= 12) dec_ctak_hits++;
                }
            }
        }
    }
    cout << "  -> Wave 14D Summary: " << dec_perms << " unique affine mod-97 decimations x (AZ/KA Poly P=1..12 + Exact 26! P=2..5 + CTAK L=1..6): "
         << "poly_hits=" << dec_poly_hits << ", exact26!_P<=5_hits=" << dec_q26_hits << ", ctak_hits=" << dec_ctak_hits << "\n";
    return 0;
}
