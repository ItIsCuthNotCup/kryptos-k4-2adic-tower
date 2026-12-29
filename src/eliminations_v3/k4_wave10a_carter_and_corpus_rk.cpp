#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
#include <iomanip>
#include <cassert>
#include <filesystem>
#include <omp.h>

using namespace std;
namespace fs = std::filesystem;

// WAVE 10A: Comprehensive Running-Key Corpus Scan
// Covers Howard Carter's "The Tomb of Tut-Ankh-Amen" Vols. 1, 2, 3, Oxford Griffith Institute
// Excavation Diaries & Journals (Seasons 1-9), Kryptos K1-K3/Morse/Tableau/Antipodes,
// Verne, Poe, Budge & Book of the Dead.
// Tests ALL 26 indicator/Caesar shifts d=0..25 simultaneously, AZ & KA, 4 modes (Vig/Beau/VarBeau/RevBeau),
// Forward & Reversed text, with OCR/typo tolerance (>=13/24 exact crib letter matches).

static const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
static const string KA_STR = "KRYPTOSABCDEFGHIJLMNQUVWXZ";
static int ka_fwd[26], ka_inv[26];
static int C_az[97], C_ka[97];
static float QG[456976];

static const int CRIB_POS[24] = {
    21,22,23,24,25,26,27,28,29,30,31,32,33,
    63,64,65,66,67,68,69,70,71,72,73
};
static int CRIB_P_AZ[24], CRIB_C_AZ[24], CRIB_P_KA[24], CRIB_C_KA[24];

static void init_tables() {
    for (int i = 0; i < 26; ++i) { ka_fwd[i] = KA_STR[i] - 'A'; ka_inv[ka_fwd[i]] = i; }
    for (int i = 0; i < 97; ++i) { C_az[i] = K4[i] - 'A'; C_ka[i] = ka_inv[C_az[i]]; }
    string c1 = "EASTNORTHEAST", c2 = "BERLINCLOCK";
    for (int i = 0; i < 13; ++i) { CRIB_P_AZ[i] = c1[i] - 'A'; CRIB_C_AZ[i] = C_az[21+i]; CRIB_P_KA[i] = ka_inv[CRIB_P_AZ[i]]; CRIB_C_KA[i] = C_ka[21+i]; }
    for (int i = 0; i < 11; ++i) { CRIB_P_AZ[13+i] = c2[i] - 'A'; CRIB_C_AZ[13+i] = C_az[63+i]; CRIB_P_KA[13+i] = ka_inv[CRIB_P_AZ[13+i]]; CRIB_C_KA[13+i] = C_ka[63+i]; }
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

static string strip_html_and_alpha(const string& raw) {
    string out; out.reserve(raw.size() / 2);
    bool in_tag = false;
    for (char ch : raw) {
        if (ch == '<') { in_tag = true; continue; }
        if (ch == '>') { in_tag = false; continue; }
        if (in_tag) continue;
        if (ch >= 'A' && ch <= 'Z') out.push_back(ch);
        else if (ch >= 'a' && ch <= 'z') out.push_back(char(ch - 'a' + 'A'));
    }
    return out;
}

// Required keystream at 24 crib positions for (alph, mode):
// mode 0: K = (C - P) % 26 (Vig: C = P + K + d)
// mode 1: K = (C + P) % 26 (Beau: C = K - P + d)
// mode 2: K = (P - C) % 26 (VarBeau: C = P - K - d)
// mode 3: K = (-(C + P)) % 26 (RevBeau)
// With arbitrary shift d in 0..25: K_req[i] - text_key[off + CRIB_POS[i]] == d (mod 26)
static void scan_corpus_string(const string& name, const string& alpha_text, bool is_rev,
                               long long& total_offsets, int& global_best, int& total_hits) {
    int N = (int)alpha_text.size();
    if (N < 97) return;
    vector<int> T_az(N), T_ka(N);
    for (int i = 0; i < N; ++i) {
        int v = alpha_text[i] - 'A';
        T_az[i] = v;
        T_ka[i] = ka_inv[v];
    }
    // Precompute required keystream at 24 crib positions for 8 combos (alph=0..1, mode=0..3)
    int req[8][24];
    for (int alph = 0; alph < 2; ++alph) {
        for (int mode = 0; mode < 4; ++mode) {
            int idx = alph * 4 + mode;
            for (int i = 0; i < 24; ++i) {
                int p = alph ? CRIB_P_KA[i] : CRIB_P_AZ[i];
                int c = alph ? CRIB_C_KA[i] : CRIB_C_AZ[i];
                req[idx][i] = (mode == 0) ? (c - p + 26) % 26
                            : (mode == 1) ? (c + p) % 26
                            : (mode == 2) ? (p - c + 26) % 26
                                          : (52 - c - p) % 26;
            }
        }
    }

    int max_off = N - 97;
    int local_best = 0;
    int local_hits = 0;
    #pragma omp parallel for schedule(dynamic, 4096) reduction(max:local_best) reduction(+:local_hits)
    for (int off = 0; off <= max_off; ++off) {
        for (int alph = 0; alph < 2; ++alph) {
            const int* T = alph ? T_ka.data() : T_az.data();
            for (int mode = 0; mode < 4; ++mode) {
                int idx = alph * 4 + mode;
                int dcnt[26] = {0};
                int best_m = 0, best_d = 0;
                for (int i = 0; i < 24; ++i) {
                    int d = (req[idx][i] - T[off + CRIB_POS[i]] + 26) % 26;
                    int cnt = ++dcnt[d];
                    if (cnt > best_m) { best_m = cnt; best_d = d; }
                }
                if (best_m > local_best) local_best = best_m;
                if (best_m >= 12) {
                    // Decrypt full 97 chars and score quadgrams!
                    int pt[97];
                    for (int i = 0; i < 97; ++i) {
                        int k = (T[off + i] + best_d) % 26;
                        int ci = alph ? C_ka[i] : C_az[i];
                        int pi = (mode == 0) ? (ci - k + 26) % 26
                               : (mode == 1) ? (k - ci + 26) % 26
                               : (mode == 2) ? (ci + k) % 26
                                             : (52 - ci - k) % 26;
                        pt[i] = alph ? ka_fwd[pi] : pi;
                    }
                    double qg = score_qg(pt, 97);
                    #pragma omp critical
                    {
                        local_hits++;
                        cout << "  [10A RK CANDIDATE] src=" << name << (is_rev ? "_REV" : "")
                             << " off=" << off << " alph=" << (alph ? "KA" : "AZ") << " mode=" << mode
                             << " d=" << best_d << " match=" << best_m << "/24 qg=" << fixed << setprecision(3) << qg
                             << " KEY=" << alpha_text.substr(off, 30) << "... PT=" << to_str_az(pt, 97) << endl;
                    }
                }
            }
        }
    }
    total_offsets += (long long)(max_off + 1) * 8LL * 26LL; // effective shift-aligned checks
    if (local_best > global_best) global_best = local_best;
    total_hits += local_hits;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        cerr << "Usage: " << argv[0] << " <quadgrams.bin> <corpus_dir>\n";
        return 1;
    }
    init_tables();
    {
        ifstream f(argv[1], ios::binary);
        if (!f) { cerr << "Failed to open quadgrams.bin\n"; return 1; }
        f.read(reinterpret_cast<char*>(QG), sizeof(QG));
    }

    cout << "=== WAVE 10A: HOWARD CARTER (VOLS 1-3 + GRIFFITH DIARIES) & KRYPTOS/EGYPT RUNNING-KEY SCAN ===" << endl;

    // M10 Positive Control: encrypt 97-char English with KA Running-Key from Carter text + shift d=7 + 2 OCR typos!
    {
        string key_src = "SLOWLYDESPARATLYSLOWLYTHEREMAINSOFPASSAGEDEBRISTHATENCUMBEREDTHELOWERPARTOFTHEDOORWAYWASREMOVEDWITHTREMBLINGHANDSIMADEATINYBREACH";
        string pt = "INTHEBEGINNINGTHEREWA" "EASTNORTHEAST" "ANDTHENTHEENTIRESECRETINTENDE" "BERLINCLOCK" "ISTHEREEVENANYMOREINTHE";
        int ct[97];
        for (int i = 0; i < 97; ++i) {
            int p = ka_inv[pt[i] - 'A'];
            int k = (ka_inv[key_src[10 + i] - 'A'] + 7) % 26;
            ct[i] = ka_fwd[(p + k) % 26];
        }
        // Corrupt 2 chars in key_src to simulate OCR errors!
        string noisy = key_src; noisy[10 + 25] = 'Z'; noisy[10 + 66] = 'Q';
        int dcnt[26] = {0}, bm = 0, bd = 0;
        for (int i = 0; i < 24; ++i) {
            int pos = CRIB_POS[i];
            int req = (ka_inv[ct[pos]] - ka_inv[pt[pos] - 'A'] + 26) % 26;
            int d = (req - ka_inv[noisy[10 + pos] - 'A'] + 26) % 26;
            if (++dcnt[d] > bm) { bm = dcnt[d]; bd = d; }
        }
        cout << "[M10 Control 10A] Shift-Invariant KA Running-Key (d=7, 2 OCR errors): "
             << (bm >= 22 && bd == 7 ? "PASS" : "FAIL") << " (" << bm << "/24, d=" << bd << ")" << endl;
        assert(bm >= 22 && bd == 7);
    }

    // Internal Kryptos Sculpture Texts (K1-K3 CT & PT, Morse, Tableau, Berlin World Clock cities)
    vector<pair<string, string>> internal_texts = {
        {"kryptos_k1k2k3_pt",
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
        {"kryptos_k1k2k3_ct",
         "EMUFPHZLRFAXYUSDJKZLDKRNSHGNFIVJYQTQUXQBQVYUVLLTREVJYQTMKYRDMFD"
         "VFPJUDEEHZWETZYVGWHKKQETGFQJNCEGGWHKKDQMCPFQZDQMMIAGPFXHQRLGTIMVMZJANQLVKQEDAGDVFRPJUNGEUNAQZGZLECGYUXUEENJTBJLBQCRTBJDFHRRYIZETKZEMVDUFKSJHKFWHKUWQLSZFTIHHDDDUVHDWKBFUFPWNTDFIYCUQZEREEVLDKFEZMOQQJLTTUGSYQPFEUNLAVIDXFLGGTEZFKZBSFDQVGOGIPUFXHHDRKFFHQNTGPUAECNUVPDJMQCLQUMUNEDFQELZZVRRGKFFVOEEXBDMVPNFQXEZLGREDNQFMPNZGLFLPMRJQYALMGNUVPDXVKPDQUMEBEDMHDAFMJGZNUPLGEWJLLAETG"
         "ENDYAHROHNLSRHEOCPTEOIBIDYSHNAIACHTNREYULDSLLSLLNOHSNOSMRWXMNETPRNGATIHNRARPESLNNELEBLPIIACAEWMTWNDITEENRAHCTENEUDRETNHAEOETFOLSEDTIWENHAEIOYTEYQHEENCTAYCREIFTBRSPAMHHEWENATAMATEGYEERLBTEEFOASFIOTUETUAEOTOARMAEERTNRTIBSEDDNIAAHTTMSTEWPIEROAGRIEWFEBAECTDDHILCEIHSITEGOEAOSDDRYDLORITRKLMLEHAGTDHARDPNEOHMGFMFEUHEECDMRIPFEIMEHNLSSTTRTVDOHW"},
        {"kryptos_morse",
         "VIRTUALLYINVISIBLEEEEEEESHADOWEEEEEFORCESEEEEELUCIDEEEEEMEMORYEEEEEETISYOURPOSITIONEEEEESOSEEEEERQEEEEEDIGETALINTERPRETATU"},
        {"kryptos_tableau_rows",
         "ABCDEFGHIJKLMNOPQRSTUVWXYZABCD"
         "AKRYPTOSABCDEFGHIJLMNQUVWXZKRYP"
         "BRYPTOSABCDEFGHIJLMNQUVWXZKRYPT"
         "CYPTOSABCDEFGHIJLMNQUVWXZKRYPTO"
         "DPTOSABCDEFGHIJLMNQUVWXZKRYPTOS"
         "ETOSABCDEFGHIJLMNQUVWXZKRYPTOSA"
         "FOSABCDEFGHIJLMNQUVWXZKRYPTOSAB"
         "GSABCDEFGHIJLMNQUVWXZKRYPTOSABC"
         "HABCDEFGHIJLMNQUVWXZKRYPTOSABCD"
         "IBCDEFGHIJLMNQUVWXZKRYPTOSABCDE"
         "JCDEFGHIJLMNQUVWXZKRYPTOSABCDEF"
         "KDEFGHIJLMNQUVWXZKRYPTOSABCDEFG"
         "LEFGHIJLMNQUVWXZKRYPTOSABCDEFGH"
         "MFGHIJLMNQUVWXZKRYPTOSABCDEFGHI"
         "NGHIJLMNQUVWXZKRYPTOSABCDEFGHIJL"
         "OHIJLMNQUVWXZKRYPTOSABCDEFGHIJL"
         "PIJLMNQUVWXZKRYPTOSABCDEFGHIJLM"
         "QJLMNQUVWXZKRYPTOSABCDEFGHIJLMN"
         "RLMNQUVWXZKRYPTOSABCDEFGHIJLMNQ"
         "SMNQUVWXZKRYPTOSABCDEFGHIJLMNQU"
         "TNQUVWXZKRYPTOSABCDEFGHIJLMNQUV"
         "UQUVWXZKRYPTOSABCDEFGHIJLMNQUVW"
         "VUVWXZKRYPTOSABCDEFGHIJLMNQUVWX"
         "WVWXZKRYPTOSABCDEFGHIJLMNQUVWXZ"
         "XWXZKRYPTOSABCDEFGHIJLMNQUVWXZK"
         "YXZKRYPTOSABCDEFGHIJLMNQUVWXZKR"
         "ZZKRYPTOSABCDEFGHIJLMNQUVWXZKRY"}
    };

    long long total_checks = 0;
    int global_best = 0, total_hits = 0;
    long long total_letters = 0;

    for (auto& [nm, txt] : internal_texts) {
        total_letters += (long long)txt.size();
        scan_corpus_string(nm, txt, false, total_checks, global_best, total_hits);
        string rev = txt; reverse(rev.begin(), rev.end());
        scan_corpus_string(nm, rev, true, total_checks, global_best, total_hits);
    }

    // Load all corpus files from directory
    vector<fs::path> files;
    for (const auto& entry : fs::directory_iterator(argv[2])) {
        if (entry.is_regular_file() && entry.path().extension() == ".txt")
            files.push_back(entry.path());
    }
    sort(files.begin(), files.end());
    for (const auto& p : files) {
        if (p.filename().string().find("_meta") != string::npos) continue;
        ifstream f(p);
        string raw((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
        string clean = strip_html_and_alpha(raw);
        if (clean.size() < 97) continue;
        total_letters += (long long)clean.size();
        int prev_best = global_best;
        scan_corpus_string(p.stem().string(), clean, false, total_checks, global_best, total_hits);
        string rev = clean; reverse(rev.begin(), rev.end());
        scan_corpus_string(p.stem().string(), rev, true, total_checks, global_best, total_hits);
        cout << "  Scanned " << setw(30) << left << p.stem().string()
             << " letters=" << setw(8) << right << clean.size()
             << " best_so_far=" << global_best << "/24" << (global_best > prev_best ? " (NEW BEST)" : "") << endl;
    }
    cout << "  -> Wave 10A Summary: " << files.size() << " corpus files + 4 sculpture texts ("
         << total_letters << " letters, " << total_checks << " shift-aligned running-key checks, fwd+rev): "
         << "global_best=" << global_best << "/24, candidates(>=12/24)=" << total_hits << "\n\n";
    return 0;
}
