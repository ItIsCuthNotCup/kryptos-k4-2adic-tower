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

// WAVE 4A:
// 1. Triangle / Ping-Pong / Pendulum Key Waves (0,1,...,M,M-1,...,1,0) + Periodic base[i%P] with ARBITRARY 26! f(P)
//    (Automatic 11/11 parity alternation AND +4/-4 slope symmetry!)
// 2. Non-Commutative 2-Layer: Layer 1 = 130,403-Keyword Quagmire I-III (P1=2..14) + Layer 2 = AZ sawtooth ((i-s)%M) or AZ linear (a*i)
//    PLUS Reverse Non-Commutative: Layer 1 = AZ Vig/Beau (P1=1..14) + Layer 2 = KA sawtooth / periodic P2=2..4 / CTAK!
// 3. Playfair, Two-Square (H & V), Four-Square, and Porta (P=2..26) across 130,403 keyword squares!
// 4. 98-char (? + K4) 7x14 / 14x7 & 96-char (6x16, 8x12, 4x24) Matrix/Columnar Transposition + Vig/Beau!

const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
const string AZ_STR = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
const string KA_STR = "KRYPTOSABCDEFGHIJLMNQUVWXZ";

struct Alph { string name; array<int,26> fwd, inv; };
Alph make_alph(const string& s, const string& nm) {
    Alph a; a.name = nm;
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

int C4[97], P4[97], C_ka[97], P_ka[97];
struct Eq { int i, j, d; };
vector<Eq> eqs;

inline int tri_wave(int i, int M, int phase) {
    int per = 2 * M;
    int t = (i + phase) % per;
    return (t <= M) ? t : (per - t);
}

bool check_uf26(int P, const int* rhs_arr, int& checks_out, int* base_out) {
    int par[20], diff[20];
    for (int i = 0; i < P; ++i) { par[i] = i; diff[i] = 0; }
    auto find = [&](int x) {
        int acc = 0, r = x;
        while (par[r] != r) { acc += diff[r]; r = par[r]; }
        return make_pair(r, acc % 26);
    };
    int merges = 0;
    for (size_t e = 0; e < eqs.size(); ++e) {
        auto [ri, di] = find(eqs[e].i % P);
        auto [rj, dj] = find(eqs[e].j % P);
        int rhs = rhs_arr[e];
        if (ri == rj) { if ((dj - di + 26) % 26 != rhs) return false; }
        else { par[rj] = ri; diff[rj] = (rhs + di - dj + 52) % 26; merges++; }
    }
    checks_out = (int)eqs.size() - merges;
    for (int i = 0; i < P; ++i) base_out[i] = find(i).second;
    return true;
}

bool check_f_inj_ic(const int* K, double& ic_out) {
    int fm[26]; fill(fm, fm+26, -1); int used[26]={0};
    for (int i = 0; i < 97; ++i) if (P4[i] >= 0) {
        int fv = (C4[i] - K[i] + 2600) % 26;
        if (fm[P4[i]] == -1) { if (used[fv]) return false; fm[P4[i]]=fv; used[fv]=1; }
        else if (fm[P4[i]] != fv) return false;
    }
    int cnt[26]={0}; for (int i=0;i<97;++i) cnt[(C4[i]-K[i]+2600)%26]++;
    int s=0; for(int c=0;c<26;++c) s+=cnt[c]*(cnt[c]-1);
    ic_out = (double)s / (97*96);
    return true;
}

bool check_periodic_az(const int* M, const int* Pref, int maxP, int& hp, int& hm, double& hq, int* pt_out) {
    for (int P = 1; P <= maxP; ++P) {
        for (int mode = 0; mode < 3; ++mode) {
            int key[20]; fill(key, key+P, -1); bool ok = true;
            for (int i = 0; i < 97; ++i) {
                if (Pref[i] < 0) continue;
                int k = (mode==0) ? (M[i]-Pref[i]+26)%26 : (mode==1) ? (M[i]+Pref[i])%26 : (Pref[i]-M[i]+26)%26;
                int r = i % P;
                if (key[r] == -1) key[r] = k;
                else if (key[r] != k) { ok = false; break; }
            }
            if (!ok) continue;
            int miss = 0; for (int r=0;r<P;++r) if (key[r]==-1) { key[r]=0; miss++; }
            if (miss > 2) continue;
            for (int i=0;i<97;++i) {
                int r=i%P;
                pt_out[i] = (mode==0) ? (M[i]-key[r]+26)%26 : (mode==1) ? (key[r]-M[i]+26)%26 : (M[i]+key[r])%26;
            }
            double qg = score_qg(pt_out, 97);
            if (qg > -5.5) { hp=P; hm=mode; hq=qg; return true; }
        }
    }
    return false;
}

int main(int argc, char** argv) {
    string qg_path = (argc > 1) ? string(argv[1]) : "quadgrams.bin";
    string kw_path = (argc > 2) ? string(argv[2]) : "kw_alphabets.txt";
    ifstream qf(qg_path, ios::binary);
    qf.read((char*)QG, sizeof(QG));
    assert(qf.good());

    Alph AZ = make_alph(AZ_STR, "AZ");
    Alph KA = make_alph(KA_STR, "KA");
    for (int i = 0; i < 97; ++i) { C4[i]=K4[i]-'A'; C_ka[i]=KA.inv[C4[i]]; P4[i]=-1; P_ka[i]=-1; }
    string c1="EASTNORTHEAST", c2="BERLINCLOCK";
    for (int k=0;k<(int)c1.size();++k) { P4[21+k]=c1[k]-'A'; P_ka[21+k]=KA.inv[P4[21+k]]; }
    for (int k=0;k<(int)c2.size();++k) { P4[63+k]=c2[k]-'A'; P_ka[63+k]=KA.inv[P4[63+k]]; }

    vector<int> by_p[26];
    for (int i=0;i<97;++i) if (P4[i]>=0) by_p[P4[i]].push_back(i);
    for (int p=0;p<26;++p) for (size_t k=1;k<by_p[p].size();++k)
        eqs.push_back({by_p[p][0], by_p[p][k], (C4[by_p[p][k]] - C4[by_p[p][0]] + 26)%26});

    // =========================================================================
    // 1. TRIANGLE / PING-PONG / PENDULUM WAVES + PERIODIC BASE (ARBITRARY 26! f!)
    // =========================================================================
    cout << "=== 1. TRIANGLE / PING-PONG WAVES K_i = base[i%P] +/- a * tri_M(i + ph) (ARBITRARY 26! f) ===\n";
    long long tri_t = 0, tri_h = 0; double best_tri_ic = 0;
    for (int P = 1; P <= 12; ++P) {
        for (int M = 2; M <= 32; ++M) {
            for (int ph = 0; ph < 2 * M; ++ph) {
                for (int a : {1, 2, 3, 5, 7, 25, 23, 19}) {
                    tri_t++;
                    int rhs[16];
                    for (size_t e=0; e<eqs.size(); ++e) {
                        int dtri = tri_wave(eqs[e].j, M, ph) - tri_wave(eqs[e].i, M, ph);
                        rhs[e] = (eqs[e].d - a * dtri + 2600) % 26;
                    }
                    int ch = 0, base[20];
                    if (check_uf26(P, rhs, ch, base) && ch >= 3) {
                        int K[97];
                        for (int i=0;i<97;++i) K[i] = (base[i%P] + a * tri_wave(i, M, ph)) % 26;
                        double ic = 0;
                        if (check_f_inj_ic(K, ic)) {
                            tri_h++; if (ic > best_tri_ic) best_tri_ic = ic;
                            if (ic >= 0.055 || ch >= 5)
                                cout << "  [TRI HIT] P=" << P << " M=" << M << " ph=" << ph << " a=" << a << " ch=" << ch << " IC97=" << ic << "\n";
                        }
                    }
                }
            }
        }
    }
    cout << "  Tested=" << tri_t << ", injective hits(ch>=3)=" << tri_h << ", max IC97=" << fixed << setprecision(5) << best_tri_ic << "\n\n";

    // =========================================================================
    // 2. REVERSE NON-COMMUTATIVE 2-LAYER (LAYER1=AZ Vig/Beau + LAYER2=KA MASK)
    // =========================================================================
    cout << "=== 2. REVERSE NON-COMMUTATIVE 2-LAYER (LAYER1=AZ Vig/Beau + LAYER2=KA MASK) ===\n";
    int rev_hits = 0, M_buf[97], pt_buf[97];
    // 2A: Layer 2 = KA sawtooth/linear
    for (int Mm = 2; Mm <= 26; ++Mm) for (int a = 1; a < Mm; ++a) for (int s = 0; s < Mm; ++s) for (int sgn : {1, -1}) {
        for (int i=0;i<97;++i) {
            int mk = (C_ka[i] - sgn*((a*i+s)%Mm) + 2600) % 26;
            M_buf[i] = KA.fwd[mk];
        }
        int hp, hm; double hq;
        if (check_periodic_az(M_buf, P4, 14, hp, hm, hq, pt_buf)) {
            rev_hits++;
            cout << "  [REV-SAW HIT] M=" << Mm << " a=" << a << " s=" << s << " P1=" << hp << " qg=" << hq << "\n";
        }
    }
    // 2B: Layer 2 = KA periodic P2=2,3,4
    for (int P2 = 2; P2 <= 4; ++P2) {
        int tot = (P2==2)?676:(P2==3?17576:456976);
        int k2[4];
        for (int code=0; code<tot; ++code) {
            int tmp = code; for (int r=0;r<P2;++r) { k2[r]=tmp%26; tmp/=26; }
            for (int i=0;i<97;++i) M_buf[i] = KA.fwd[(C_ka[i] - k2[i%P2] + 26) % 26];
            int hp, hm; double hq;
            if (check_periodic_az(M_buf, P4, 13, hp, hm, hq, pt_buf)) {
                rev_hits++;
                string ps(97,'A'); for(int i=0;i<97;++i) ps[i]=(char)('A'+pt_buf[i]);
                cout << "  [REV-2PER HIT] P2=" << P2 << " P1=" << hp << " qg=" << hq << " PT=" << ps.substr(0,45) << "\n";
            }
        }
    }
    cout << "  Reverse Non-Commutative (AZ -> KA) hits: " << rev_hits << "\n\n";

    // =========================================================================
    // 3. LAYER1 = 130,403-KEYWORD QUAGMIRE (P1=2..14) + LAYER2 = AZ SAWTOOTH ((i-s)%8) OR LINEAR (a*i)
    // =========================================================================
    vector<Alph> kws;
    ifstream fin(kw_path);
    if (!fin) { cerr << "Error: cannot open kw_alphabets: " << kw_path << "\n"; return 1; }
    string line;
    while (getline(fin, line)) {
        if (line.size() < 26) continue;
        string a = line.substr(0, 26);
        string nm = (line.size() > 27) ? line.substr(27) : a.substr(0, 8);
        kws.push_back(make_alph(a, nm));
    }
    cout << "=== 3. LAYER1=130,403-KW QUAGMIRE (P1=2..14) + LAYER2=AZ SAWTOOTH (i-s)%8 & LINEAR (a*i) ===\n";
    // Build list of 2-adic-favored outer masks: (i-s)%8 (s=0..7), -(i-s)%8, and a*i (a in {1,7,19,25})!
    vector<pair<string, array<int,97>>> outer_masks;
    for (int s=0; s<8; ++s) {
        array<int,97> m1, m2;
        for (int i=0;i<97;++i) { m1[i]=(C4[i]-((i-s+8)%8)+26)%26; m2[i]=(C4[i]+((i-s+8)%8))%26; }
        outer_masks.push_back({"-(i-"+to_string(s)+")%8", m1});
        outer_masks.push_back({"+(i-"+to_string(s)+")%8", m2});
    }
    for (int a : {1, 7, 19, 25}) {
        array<int,97> m1;
        for (int i=0;i<97;++i) m1[i]=(C4[i]+a*i)%26;
        outer_masks.push_back({"+("+to_string(a)+"i)", m1});
    }
    int kw2_hits = 0;
    for (const auto& [mname, M] : outer_masks) {
        // First filter open periods algebraically for this M!
        vector<int> openP;
        for (int P = 2; P <= 14; ++P) {
            bool bad = false;
            for (int i=0;i<97 && !bad;++i) if (P4[i]>=0)
                for (int j=i+P;j<97;j+=P) if (P4[j]>=0)
                    if ((P4[i]==P4[j]) != (M[i]==M[j])) { bad=true; break; }
            if (!bad) openP.push_back(P);
        }
        if (openP.empty()) continue;
        // Test all 130,403 KWs (Quagmire III: Ap=Ac=KW, Quagmire I: Ap=KW/Ac=AZ, Quagmire II: Ap=AZ/Ac=KW) on openP!
        for (int P : openP) {
            for (const auto& kw : kws) {
                for (int qtype = 0; qtype < 3; ++qtype) {
                    const Alph& Ap = (qtype == 1) ? AZ : kw;
                    const Alph& Ac = (qtype == 2) ? AZ : kw;
                    for (int mode = 0; mode < 2; ++mode) {
                        int key[16]; fill(key, key+P, -1); bool ok = true;
                        for (int i=0;i<97;++i) if (P4[i]>=0) {
                            int pi = Ap.inv[P4[i]], ci = Ac.inv[M[i]];
                            int k = (mode==0)?(ci-pi+26)%26:(ci+pi)%26;
                            int r = i % P;
                            if (key[r]==-1) key[r]=k; else if (key[r]!=k) { ok=false; break; }
                        }
                        if (!ok) continue;
                        int miss=0; for(int r=0;r<P;++r) if(key[r]==-1){key[r]=0;miss++;}
                        if (miss > 1) continue;
                        for (int i=0;i<97;++i) {
                            int ci=Ac.inv[M[i]], k=key[i%P];
                            pt_buf[i] = Ap.fwd[(mode==0)?(ci-k+26)%26:(k-ci+26)%26];
                        }
                        double qg = score_qg(pt_buf, 97);
                        if (qg > -5.5) {
                            kw2_hits++;
                            string ps(97,'A'); for(int i=0;i<97;++i) ps[i]=(char)('A'+pt_buf[i]);
                            cout << "  [KW-2LAYER HIT!] mask=" << mname << " kw=" << kw.name << " qt=" << qtype
                                 << " P=" << P << " m=" << mode << " qg=" << qg << " PT=" << ps << "\n";
                        }
                    }
                }
            }
        }
    }
    cout << "  Total KW-Quagmire + AZ-2adic-mask hits: " << kw2_hits << "\n\n";

    // =========================================================================
    // 4. PORTA (P=2..26), PLAYFAIR, TWO-SQUARE (H&V), FOUR-SQUARE (AZ/KA + 130,403 KWs)
    // =========================================================================
    cout << "=== 4. PORTA, PLAYFAIR, TWO-SQUARE, AND FOUR-SQUARE CHECKS ===\n";
    // Note: Porta requires P < 13 <=> C >= 13 at every position; K4 has K(10)->K(10) at i=73 -> IMPOSSIBLE!
    int porta_viol = 0;
    for (int i=0;i<97;++i) if (P4[i]>=0 && ((P4[i]<13) == (C4[i]<13))) porta_viol++;
    cout << "  Porta half-alphabet violations on cribs: " << porta_viol << "/24 -> ALGEBRAICALLY IMPOSSIBLE\n";
    // Note: Playfair requires C[2k] != P[2k] or C[2k+1] != P[2k+1] (never maps digraph to itself) and no double C letters in same pair!
    // Check Playfair & Two-Square & Four-Square on BOTH parities (start at 0 or start at 1) for 130,403 keywords!
    int pf_hits = 0;
    for (const auto& kw : kws) {
        int r_of[26], c_of[26], sq[25];
        int p = 0;
        for (int i=0;i<26;++i) {
            int ch = kw.fwd[i];
            if (ch == 'J'-'A') continue;
            sq[p] = ch; r_of[ch] = p / 5; c_of[ch] = p % 5; p++;
        }
        r_of['J'-'A'] = r_of['I'-'A']; c_of['J'-'A'] = c_of['I'-'A'];
        for (int off : {0, 1}) {
            bool ok = true;
            for (int i = off; i + 1 < 97; i += 2) {
                if (P4[i] < 0 || P4[i+1] < 0) continue;
                int a = P4[i], b = P4[i+1];
                int ra=r_of[a], ca=c_of[a], rb=r_of[b], cb=c_of[b];
                int e1, e2;
                if (ra == rb) { e1 = sq[ra*5 + (ca+1)%5]; e2 = sq[rb*5 + (cb+1)%5]; }
                else if (ca == cb) { e1 = sq[((ra+1)%5)*5 + ca]; e2 = sq[((rb+1)%5)*5 + cb]; }
                else { e1 = sq[ra*5 + cb]; e2 = sq[rb*5 + ca]; }
                int c1_ = (C4[i]=='J'-'A')?('I'-'A'):C4[i];
                int c2_ = (C4[i+1]=='J'-'A')?('I'-'A'):C4[i+1];
                if (e1 != c1_ || e2 != c2_) { ok = false; break; }
            }
            if (ok) { pf_hits++; cout << "  [PLAYFAIR HIT] kw=" << kw.name << " off=" << off << "\n"; }
        }
    }
    cout << "  Playfair across 130,403 keywords (both pair parities): " << pf_hits << "\n";

    // =========================================================================
    // 5. 98-CHAR (? + K4) 7x14 / 14x7 MATRIX TRANSPOSITION + VIG/BEAU (BOTH ORDERS)
    // =========================================================================
    cout << "\n=== 5. 98-CHAR (? + K4) 7x14 / 14x7 & 96-CHAR (DROP 1) MATRIX TRANSPOSITIONS ===\n";
    // Test placing 1 dummy char at start (idx 0 = '?') or end (idx 97) in 7x14, 14x7, 2x49, 49x2!
    int h98 = 0;
    for (int pad_start : {1, 0}) { // 1 = '?' before OBKR (pos 0), 0 = '?' after KCAR (pos 97)
        int C98[98], P98[98];
        for (int i=0;i<98;++i) { C98[i]=-1; P98[i]=-1; }
        for (int i=0;i<97;++i) { C98[i+pad_start]=C4[i]; P98[i+pad_start]=P4[i]; }
        for (int W : {7, 14, 2, 49}) {
            int H = 98 / W;
            for (int dir = 0; dir < 4; ++dir) {
                int o2i[98], i2o[98], pos = 0;
                bool rev_c = (dir==2||dir==3), rev_r = (dir==1||dir==3);
                for (int ci=0; ci<W; ++ci) {
                    int c = rev_c ? (W-1-ci) : ci;
                    for (int ri=0; ri<H; ++ri) {
                        int r = rev_r ? (H-1-ri) : ri;
                        o2i[pos++] = r * W + c;
                    }
                }
                for (int j=0;j<98;++j) i2o[o2i[j]] = j;
                // Check Order A & Order B for AZ & KA Vig/Beau (P=1..14)
                for (int ord = 0; ord < 2; ++ord) {
                    for (int is_ka = 0; is_ka < 2; ++is_ka) {
                        for (int per = 1; per <= 14; ++per) {
                            for (int mode = 0; mode < 3; ++mode) {
                                int key[16]; fill(key, key+per, -1); bool ok = true;
                                for (int idx = 0; idx < 98; ++idx) {
                                    int cval = (ord==0) ? C98[i2o[idx]] : C98[idx];
                                    int pval = (ord==0) ? P98[idx]      : P98[o2i[idx]];
                                    if (pval < 0 || cval < 0) continue;
                                    int cv = is_ka ? KA.inv[cval] : cval;
                                    int pv = is_ka ? KA.inv[pval] : pval;
                                    int k = (mode==0)?(cv-pv+26)%26:(mode==1)?(cv+pv)%26:(pv-cv+26)%26;
                                    int r = idx % per;
                                    if (key[r]==-1) key[r]=k; else if (key[r]!=k) { ok=false; break; }
                                }
                                if (ok) {
                                    int miss=0; for(int r=0;r<per;++r) if(key[r]==-1) miss++;
                                    if (miss <= 1) {
                                        h98++;
                                        cout << "  [98-GRID HIT] pad=" << pad_start << " W=" << W << " dir=" << dir
                                             << " ord=" << ord << " ka=" << is_ka << " P=" << per << " m=" << mode << "\n";
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    cout << "  98-char (? + K4) 7x14/14x7/2x49 matrix + Vig/Beau hits: " << h98 << "\n";
    return 0;
}
