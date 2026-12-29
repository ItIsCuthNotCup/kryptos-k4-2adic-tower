#include <algorithm>
#include <array>
#include <cassert>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <string>
#include <vector>

using namespace std;

// WAVE 16: 2-ADIC SLOPE (C_i + b*i) x TRANSPOSITION, K1-K3 CROSS-PANEL ARBITRARY-26!,
//          BERLIN-CLOCK ROW-CHUNK TRANSPOSITIONS (1-4-4-11-4), & ANTIPODES REVERSE CHECKS.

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
static array<int, 26> AZ_INV, KA_INV, KA_ENC;

static int mod26(int x) { int r = x % 26; return r < 0 ? r + 26 : r; }

static double calc_ic(const int* arr, int n) {
    if (n < 2) return 0.0;
    int cnt[26] = {};
    for (int i = 0; i < n; ++i) if (arr[i] >= 0 && arr[i] < 26) cnt[arr[i]]++;
    double num = 0.0;
    for (int c = 0; c < 26; ++c) num += cnt[c] * (cnt[c] - 1);
    return num / (double)(n * (n - 1));
}

static bool check_poly(const array<int, 97>& ct, const vector<CribPt>& cribs,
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

static bool check_26fact(const array<int, 97>& ct, const vector<CribPt>& cribs,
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

int main() {
    for (int i = 0; i < 97; ++i) K4[i] = K4_STR[i] - 'A';
    for (int i = 0; i < 26; ++i) {
        AZ_INV[i] = i;
        KA_ENC[i] = KA_STR[i] - 'A';
        KA_INV[KA_ENC[i]] = i;
    }

    // =========================================================================
    // WAVE 16A: 2-ADIC SLOPE (C_i + b*i) x COLUMNAR (W=2..6) & RAIL FENCE (R=2..12)
    // =========================================================================
    cout << "=== WAVE 16A: 2-ADIC SLOPE (C_i +/- b*i) x COLUMNAR (W=2..6) & RAIL FENCE (R=2..12) ===\n";
    vector<vector<int>> perms;
    // Columnar W=2..6 (872 perms)
    for (int W = 2; W <= 6; ++W) {
        vector<int> ord(W); iota(ord.begin(), ord.end(), 0);
        do {
            vector<int> perm; perm.reserve(97);
            for (int cr = 0; cr < W; ++cr) {
                int col = ord[cr];
                for (int r = 0; r * W + col < 97; ++r) perm.push_back(r * W + col);
            }
            perms.push_back(perm);
        } while (next_permutation(ord.begin(), ord.end()));
    }
    // Rail Fence R=2..12
    for (int R = 2; R <= 12; ++R) {
        vector<vector<int>> rails(R);
        int row = 0, dir = 1;
        for (int i = 0; i < 97; ++i) {
            rails[row].push_back(i);
            row += dir;
            if (row == R - 1 || row == 0) dir = -dir;
        }
        vector<int> perm; perm.reserve(97);
        for (auto& rl : rails) for (int x : rl) perm.push_back(x);
        perms.push_back(perm);
    }
    // Berlin Clock 1-4-4-11-4 row-chunk reversal & reversed K4 (Antipodes)
    for (int pat = 0; pat < 4; ++pat) {
        vector<int> sizes = (pat == 0) ? vector<int>{1,4,4,11,4}
                          : (pat == 1) ? vector<int>{4,11,4,4,1}
                          : (pat == 2) ? vector<int>{11,4,4,1,4}
                                       : vector<int>{4,4,11,4,1};
        vector<int> perm; perm.reserve(97);
        int pos = 0, si = 0;
        while (pos < 97) {
            int len = min(sizes[si % sizes.size()], 97 - pos);
            for (int j = len - 1; j >= 0; --j) perm.push_back(pos + j);
            pos += len; si++;
        }
        perms.push_back(perm);
    }
    {
        vector<int> revp(97);
        for (int i = 0; i < 97; ++i) revp[i] = 96 - i;
        perms.push_back(revp);
    }

    // M10 Control 16A: Columnar W=5 + slope b=7 + KA-Vig P=7
    {
        string sp = "ITWASTOTALLYINVISIBLEEASTNORTHEASTTHATSTHEPOSITIONOFTHESECONDARBERLINCLOCKINTHECENTEROFTHESTATION";
        array<int, 97> sct{};
        const auto& p0 = perms[50];
        int kw7[7] = {10, 17, 24, 15, 19, 14, 18};
        for (int i = 0; i < 97; ++i) {
            int v = mod26(KA_INV[sp[p0[i]] - 'A'] + kw7[i % 7] + 7 * i);
            sct[i] = KA_ENC[v];
        }
        // Un-slope then check poly on effective cribs
        array<int, 97> un{};
        for (int i = 0; i < 97; ++i) un[i] = KA_ENC[mod26(KA_INV[sct[i]] - 7 * i)];
        int invp[97]; for (int i = 0; i < 97; ++i) invp[p0[i]] = i;
        vector<CribPt> ce; for (auto& cp : K4_CRIBS) ce.push_back({invp[cp.pos], cp.pt});
        bool ok = check_poly(un, ce, KA_INV, 7, 0);
        cout << "[M10 Control 16A] 2-Adic Slope (b=7) + Columnar W=5 + KA-Vig P=7: " << (ok ? "PASS" : "FAIL") << "\n";
        assert(ok);
    }

    long long s16a_hits = 0;
    #pragma omp parallel for reduction(+:s16a_hits) schedule(static)
    for (size_t pi = 0; pi < perms.size(); ++pi) {
        const auto& perm = perms[pi];
        int invp[97]; for (int i = 0; i < 97; ++i) invp[perm[i]] = i;
        vector<CribPt> ce; ce.reserve(24);
        for (auto& cp : K4_CRIBS) ce.push_back({invp[cp.pos], cp.pt});
        for (int b = 0; b < 26; ++b) {
            array<int, 97> ct_az{}, ct_ka{};
            for (int i = 0; i < 97; ++i) {
                ct_az[i] = mod26(K4[i] - b * i);
                ct_ka[i] = KA_ENC[mod26(KA_INV[K4[i]] - b * i)];
            }
            for (int P = 1; P <= 12; ++P) {
                for (int m = 0; m < 3; ++m) {
                    if (check_poly(ct_az, ce, AZ_INV, P, m)) s16a_hits++;
                    if (check_poly(ct_ka, ce, KA_INV, P, m)) s16a_hits++;
                }
            }
        }
    }
    cout << "  -> Wave 16A Summary: " << perms.size() << " perms (Columnar W=2..6, Rail R=2..12, Berlin-Clock 1-4-4-11-4 reversals, Antipodes Rev) x 26 slopes x (AZ/KA P=1..12): hits=" << s16a_hits << "\n\n";

    // =========================================================================
    // WAVE 16B: K1-K3 CROSS-PANEL RUNNING KEYS UNDER ARBITRARY 26! SUBSTITUTION
    // =========================================================================
    cout << "=== WAVE 16B: K1-K3 CT/PT & MORSE CROSS-PANEL RUNNING KEYS x ARBITRARY 26! SUBSTITUTION ===\n";
    vector<pair<string, string>> ktexts = {
        {"K1K2K3_PT",
         "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHTLIESTHENUANCEOFIQLUSION"
         "ITWASTOTALLYINVISIBLEHOWSTHATPOSSIBLETHEYUSEDTHEEARTHSMAGNETICFIELDX"
         "THEINFORMATIONWASGATHEREDANDTRANSMITTEDUNDERGRUUNDTOANUNKNOWNLOCATIONX"
         "DOESLANGLEYKNOWABOUTTHISTHEYSHOULDITSBURIEDOUTTHERESOMEWHEREX"
         "WHOKNOWSTHEEXACTLOCATIONONLYWWTHISWASHISLASTMESSAGEX"
         "THIRTYEIGHTDEGREESFIFTYSEVENMINUTESSIXPOINTFIVESECONDSNORTH"
         "SEVENTYSEVENDEGREESEIGHTMINUTESFORTYFOURSECONDSWESTXLAYERTWO"
         "SLOWLYDESPARATLYSLOWLYTHEREMAINSOFPASSAGEDEBRISTHATENCUMBEREDTHELOWERPARTOFTHEDOORWAY"
         "WASREMOVEDWITHTREMBLINGHANDSIMADEATINYBREACHINTHEUPPERLEFTHANDCORNERANDTHENWIDENINGTHE"
         "HOLEALITTLEIINSERTEDTHECANDLEANDPEEREDINTHEHOTAIRESCAPINGFROMTHECHAMBERCAUSEDTHEFLAME"
         "TOFLICKERBUTPRESENTLYDETAILSOFTHEROOMWITHINEMERGEDFROMTHEMISTXCANYOUSEEANYTHINGQ"},
        {"K1K2K3_CT",
         "EMUFPHZLRFAXYUSDJKZLDKRNSHGNFIVJYQTQUXQBQVYUVLLTREVJYQTMKYRDMFD"
         "VFPJUDEEHZWETZYVGWHKKQETGFQJNCEGGWHKKDQMCPFQZDQMMIAGPFXHQRLGTIMVMZJANQLVKQEDAGDVFRPJUNGEUNAQZGZLECGYUXUEENJTBJLBQCRTBJDFHRRYIZETKZEMVDUFKSJHKFWHKUWQLSZFTIHHDDDUVHDWKBFUFPWNTDFIYCUQZEREEVLDKFEZMOQQJLTTUGSYQPFEUNLAVIDXFLGGTEZFKZBSFDQVGOGIPUFXHHDRKFFHQNTGPUAECNUVPDJMQCLQUMUNEDFQELZZVRRGKFFVOEEXBDMVPNFQXEZLGREDNQFMPNZGLFLPMRJQYALMGNUVPDXVKPDQUMEBEDMHDAFMJGZNUPLGEWJLLAETG"
         "ENDYAHROHNLSRHEOCPTEOIBIDYSHNAIACHTNREYULDSLLSLLNOHSNOSMRWXMNETPRNGATIHNRARPESLNNELEBLPIIACAEWMTWNDITEENRAHCTENEUDRETNHAEOETFOLSEDTIWENHAEIOYTEYQHEENCTAYCREIFTBRSPAMHHEWENATAMATEGYEERLBTEEFOASFIOTUETUAEOTOARMAEERTNRTIBSEDDNIAAHTTMSTEWPIEROAGRIEWFEBAECTDDHILCEIHSITEGOEAOSDDRYDLORITRKLMLEHAGTDHARDPNEOHMGFMFEUHEECDMRIPFEIMEHNLSSTTRTVDOHW"}
    };
    long long s16b_checks = 0, s16b_hits = 0;
    for (auto& [nm, txt] : ktexts) {
        for (int rev = 0; rev < 2; ++rev) {
            string s = txt;
            if (rev) reverse(s.begin(), s.end());
            int N = (int)s.size();
            for (int off = 0; off + 97 <= N; ++off) {
                array<int, 97> ks_az{}, ks_ka{};
                for (int i = 0; i < 97; ++i) {
                    int ch = s[off + i] - 'A';
                    ks_az[i] = ch; ks_ka[i] = KA_INV[ch];
                }
                for (int d = 0; d < 26; ++d) {
                    array<int, 97> ma{}, mk{};
                    for (int i = 0; i < 97; ++i) { ma[i] = mod26(ks_az[i] + d); mk[i] = mod26(ks_ka[i] + d); }
                    s16b_checks += 2;
                    double ic = 0.0;
                    if (check_26fact(K4, K4_CRIBS, ma, AZ_INV, ic) && ic > 0.060) s16b_hits++;
                    if (check_26fact(K4, K4_CRIBS, mk, KA_INV, ic) && ic > 0.060) s16b_hits++;
                }
            }
        }
    }
    cout << "  -> Wave 16B Summary: " << s16b_checks << " K1-K3 CT/PT (fwd+rev, ALL d=0..25) x Arbitrary-26! checks: hits=" << s16b_hits << "\n";
    return 0;
}
