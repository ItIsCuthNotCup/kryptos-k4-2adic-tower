#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <numeric>
#include <random>
#include <cassert>

using namespace std;

const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
int C4[97], P4[97];
float QG[456976];

double score_qg(const int* pt, int n) {
    double s = 0;
    for (int i = 0; i < n - 3; ++i)
        s += QG[((pt[i]*26 + pt[i+1])*26 + pt[i+2])*26 + pt[i+3]];
    return s / (n - 3);
}

int main(int argc, char** argv) {
    string qg_path = (argc > 1) ? string(argv[1]) : "quadgrams.bin";
    ifstream qf(qg_path, ios::binary);
    qf.read((char*)QG, sizeof(QG));
    assert(qf.good());

    for (int i=0;i<97;++i) { C4[i]=K4[i]-'A'; P4[i]=-1; }
    string c1="EASTNORTHEAST", c2="BERLINCLOCK";
    for (int k=0;k<(int)c1.size();++k) P4[21+k]=c1[k]-'A';
    for (int k=0;k<(int)c2.size();++k) P4[63+k]=c2[k]-'A';

    vector<int> by_p[26], by_c[26];
    for (int i=0;i<97;++i) if (P4[i]>=0) { by_p[P4[i]].push_back(i); by_c[C4[i]].push_back(i); }

    // 1. CHECK C_i = (f(P_i) + a*i + K[i % P]) % 26 FOR ALL a=0..25, P=1..25 (INCL. P=21, a=1!)
    //    AND CHECK IF SIMPLE VIGENERE (f(P) = P) WORKS FOR ANY (a, P)!
    cout << "=== 1. C_i = (f(P_i) + a*i + K[i % P]) % 26 FOR ALL a=0..25, P=1..25 ===\n";
    int plain_vig_lin = 0;
    for (int a = 0; a < 26; ++a) {
        for (int P = 1; P <= 25; ++P) {
            // Plain Vigenere / Beaufort with linear slope a*i
            for (int mode = 0; mode < 2; ++mode) {
                int key[30]; fill(key, key+P, -1); bool ok = true;
                for (int i=0;i<97;++i) if (P4[i]>=0) {
                    int k = (mode==0) ? (C4[i] - P4[i] - a*i + 2600) % 26 : (C4[i] + P4[i] - a*i + 2600) % 26;
                    if (key[i%P]==-1) key[i%P]=k; else if (key[i%P]!=k) { ok=false; break; }
                }
                if (ok) {
                    // Check how many crib equations actually collided (24 - #covered_residues)
                    int cov_r = 0; for (int r=0;r<P;++r) if (key[r]>=0) cov_r++;
                    int eq_hit = 24 - cov_r;
                    if (eq_hit >= 2) {
                        plain_vig_lin++;
                        // Compute covered IC!
                        int pt_cov[97], ncov = 0;
                        for (int i=0;i<97;++i) if (key[i%P]>=0) {
                            int pi = (mode==0) ? (C4[i]-a*i-key[i%P]+2600)%26 : (key[i%P]+a*i-C4[i]+2600)%26;
                            pt_cov[ncov++] = pi;
                        }
                        int cnt[26]={0}; for(int k=0;k<ncov;++k) cnt[pt_cov[k]]++;
                        int s=0; for(int c=0;c<26;++c) s+=cnt[c]*(cnt[c]-1);
                        double ic = (double)s/(ncov*(ncov-1));
                        cout << "  [PLAIN VIG/BEAU + LIN] a=" << a << " P=" << P << " m=" << mode
                             << " eq_hit=" << eq_hit << " cov=" << ncov << " IC=" << fixed << setprecision(5) << ic << "\n";
                    }
                }
            }
        }
    }
    cout << "  Plain Vig/Beau + linear slope hits (eq_hit>=2): " << plain_vig_lin << "\n";

    // Specifically check P=21, a=1 (where IC((C-i)%26) was 0.07865!) for arbitrary-26! Quagmire I!
    {
        int a = 1, P = 21;
        int C_s[97]; for (int i=0;i<97;++i) C_s[i] = (C4[i] - a*i + 2600) % 26;
        // Check bijection feasibility on C_s at P=21:
        int bad = 0;
        for (int i=0;i<97;++i) if (P4[i]>=0)
            for (int j=i+P;j<97;j+=P) if (P4[j]>=0)
                if ((P4[i]==P4[j]) != (C_s[i]==C_s[j])) bad++;
        cout << "  P=21 on (C_i - i) % 26 bijection contradictions: " << bad << "\n";
        // Also check ALL P=1..25 for a=1 (C_i - i) and a=19 (C_i + 7i)!
        for (int aa : {1, 25, 7, 19}) {
            cout << "  Arbitrary-26! Q1 feasible periods for C_i - " << aa << "*i (P=2..25): ";
            for (int per = 2; per <= 25; ++per) {
                int par[30], diff[30]; for(int r=0;r<per;++r){par[r]=r;diff[r]=0;}
                auto find = [&](int x){int acc=0,r=x;while(par[r]!=r){acc+=diff[r];r=par[r];}return make_pair(r,acc%26);};
                bool ok = true;
                for (int p=0;p<26 && ok;++p) for (size_t k=1;k<by_p[p].size();++k) {
                    int i=by_p[p][0], j=by_p[p][k];
                    int rhs = ((C4[j]-aa*j) - (C4[i]-aa*i) + 26000) % 26;
                    auto [ri,di]=find(i%per); auto [rj,dj]=find(j%per);
                    if (ri==rj) { if ((dj-di+26)%26 != rhs) { ok=false; break; } }
                    else { par[rj]=ri; diff[rj]=(rhs+di-dj+52)%26; }
                }
                if (ok) cout << per << " ";
            }
            cout << "\n";
        }
    }

    // 2. CHECK EXACT QUAGMIRE II (Ap=AZ, ARBITRARY 26! Ac) AT P=13, 16, 19, 20!
    cout << "\n=== 2. EXACT ARBITRARY-26! QUAGMIRE II (Ap=AZ, ANY 26! Ac) AT P=13, 16, 19, 20 ===\n";
    for (int P : {13, 16, 19, 20}) {
        int par[30], diff[30]; for(int r=0;r<P;++r){par[r]=r;diff[r]=0;}
        auto find = [&](int x){int acc=0,r=x;while(par[r]!=r){acc+=diff[r];r=par[r];}return make_pair(r,acc%26);};
        bool ok = true;
        for (int c=0;c<26 && ok;++c) for (size_t k=1;k<by_c[c].size();++k) {
            int i=by_c[c][0], j=by_c[c][k];
            // Ac^-1(C_i) = (P_i + K[i%P]) % 26 => same C => K[j%P] - K[i%P] = P_i - P_j (mod 26)
            int rhs = (P4[i] - P4[j] + 26) % 26;
            auto [ri,di]=find(i%P); auto [rj,dj]=find(j%P);
            if (ri==rj) { if ((dj-di+26)%26 != rhs) { ok=false; break; } }
            else { par[rj]=ri; diff[rj]=(rhs+di-dj+52)%26; }
        }
        if (!ok) { cout << "  P=" << P << ": INCONSISTENT\n"; continue; }
        bool has_c[30]={false}; for(int i=0;i<97;++i) if(P4[i]>=0) has_c[i%P]=true;
        int root_of[30], off_of[30]; vector<int> crib_roots;
        for (int r=0;r<P;++r) {
            auto [rt,df]=find(r); root_of[r]=rt; off_of[r]=df;
            if (rt==r) {
                bool hc=false; for(int x=0;x<P;++x) if(find(x).first==rt && has_c[x]) hc=true;
                if (hc) crib_roots.push_back(rt);
            }
        }
        int nf = (int)crib_roots.size() - 1;
        cout << "  P=" << P << ": crib_roots=" << crib_roots.size() << " (free=" << nf << ")";
        if (nf <= 4) {
            long long tot = 1; for(int k=0;k<nf;++k) tot*=26;
            long long inj = 0; double best_qg = -99.0;
            int cv[30]={0}, K[30];
            bool is_cov[30]={false}; for(int r=0;r<P;++r) for(int rt:crib_roots) if(root_of[r]==rt) is_cov[r]=true;
            for (long long code=0; code<tot; ++code) {
                long long tmp=code; cv[crib_roots[0]]=0;
                for(int k=0;k<nf;++k){cv[crib_roots[k+1]]=tmp%26; tmp/=26;}
                for(int r=0;r<P;++r) K[r]=(cv[root_of[r]]+off_of[r])%26;
                // Check injectivity of g(C) = (P_i + K[i%P]) % 26 across all 24 cribs!
                int gm[26]; fill(gm,gm+26,-1); int used[26]={0}; bool gok=true;
                for(int i=0;i<97;++i) if(P4[i]>=0) {
                    int gv = (P4[i] + K[i%P]) % 26;
                    if (gm[C4[i]]==-1) { if(used[gv]){gok=false;break;} gm[C4[i]]=gv; used[gv]=1; }
                    else if (gm[C4[i]]!=gv) { gok=false; break; }
                }
                if (!gok) continue;
                inj++;
                // Compute IC of decrypted P_i = (g(C_i) - K[i%P]) % 26 over all positions where C_i has known g(C_i) AND is_cov[i%P]!
                int cnt[26]={0}, ncov=0;
                for (int i=0;i<97;++i) if (is_cov[i%P] && gm[C4[i]]>=0) {
                    cnt[(gm[C4[i]] - K[i%P] + 26) % 26]++; ncov++;
                }
                int s=0; for(int c=0;c<26;++c) s+=cnt[c]*(cnt[c]-1);
                double ic = (ncov>=2) ? (double)s/(ncov*(ncov-1)) : 0.0;
                if (ic > best_qg) best_qg = ic;
            }
            cout << " -> injective=" << inj << "/" << tot << ", max known-C IC=" << fixed << setprecision(5) << best_qg << "\n";
        } else cout << " (too many free roots)\n";
    }
    return 0;
}
