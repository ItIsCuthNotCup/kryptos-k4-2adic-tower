#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <algorithm>
using namespace std;

const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
const string KA = "KRYPTOSABCDEFGHIJLMNQUVWXZ";

int main(int argc, char** argv) {
    int ka_inv[26]; for (int i=0;i<26;++i) ka_inv[KA[i]-'A'] = i;
    int C[97], CK[97], P[97], PK[97];
    for (int i=0;i<97;++i) { C[i]=K4[i]-'A'; CK[i]=ka_inv[C[i]]; P[i]=-1; PK[i]=-1; }
    string c1="EASTNORTHEAST", c2="BERLINCLOCK";
    for (int k=0;k<(int)c1.size();++k) { P[21+k]=c1[k]-'A'; PK[21+k]=ka_inv[P[21+k]]; }
    for (int k=0;k<(int)c2.size();++k) { P[63+k]=c2[k]-'A'; PK[63+k]=ka_inv[P[63+k]]; }

    vector<int> pos;
    for (int i=0;i<97;++i) if (P[i]>=0) pos.push_back(i);
    const char* mnames[7] = {"AZ_Vig","AZ_VBe","AZ_Beau","KA_Vig","KA_Beau","Q1_Vig","Q2_Vig"};
    char exp_ch[7][24];
    for (int k=0;k<24;++k) {
        int i = pos[k];
        exp_ch[0][k] = 'A' + (C[i]-P[i]+26)%26;
        exp_ch[1][k] = 'A' + (P[i]-C[i]+26)%26;
        exp_ch[2][k] = 'A' + (C[i]+P[i])%26;
        exp_ch[3][k] = KA[(CK[i]-PK[i]+26)%26];
        exp_ch[4][k] = KA[(CK[i]+PK[i])%26];
        exp_ch[5][k] = 'A' + (C[i]-PK[i]+26)%26;
        exp_ch[6][k] = KA[(CK[i]-P[i]+26)%26];
    }

    string rk_path = (argc > 1) ? string(argv[1]) : "rk_corpus.txt";
    ifstream fin(rk_path);
    if (!fin) { cerr << "Error: cannot open running-key corpus: " << rk_path << "\n"; return 1; }
    string line, name;
    long long total_offsets = 0; int hits = 0;
    while (getline(fin, line)) {
        if (line.empty()) continue;
        if (line[0] == '>') { name = line.substr(1); continue; }
        for (int rev = 0; rev < 2; ++rev) {
            string txt = line;
            if (rev) reverse(txt.begin(), txt.end());
            int N = (int)txt.size();
            for (int off = 0; off + 97 <= N; ++off) {
                total_offsets++;
                for (int m = 0; m < 7; ++m) {
                    int cnt = 0;
                    for (int k = 0; k < 24; ++k) if (txt[off + pos[k]] == exp_ch[m][k]) cnt++;
                    if (cnt >= 10) {
                        hits++;
                        cout << "  [RK HIT] src=" << name << (rev?"(REV)":"") << " off=" << off
                             << " mode=" << mnames[m] << " match=" << cnt << "/24 key=" << txt.substr(off, 45) << "...\n";
                    }
                }
            }
        }
    }
    cout << "Running-key scan complete: " << total_offsets << " offsets x 7 modes = " << total_offsets*7
         << " checks, hits(>=10/24)=" << hits << "\n";
    return 0;
}
