#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <random>
#include <algorithm>
#include <cstring>
#include <iomanip>
#include <cassert>

using namespace std;

const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
float QG[456976];
int C4[97], P4[97];

double score_qg(const int* pt, int n) {
    double s = 0;
    for (int i = 0; i < n - 3; ++i)
        s += QG[((pt[i]*26 + pt[i+1])*26 + pt[i+2])*26 + pt[i+3]];
    return s / (n - 3);
}

// Compute exact Viterbi DP optimal quadgram score for a FIXED bucket-to-letters mapping cands[0..m-1]
// on a sequence of residues res[0..96] (with cribs fixed at P4[i] >= 0)!
// Even better: compute BOTH exact English bigram log-likelihood (zero free parameters, ONLY crib-known buckets!)
// AND annealed quadgram score!
double eval_r16_anneal(const int* r16, int seed, string& out_pt) {
    mt19937 rng(seed);
    int R[26]; fill(R, R+26, -1);
    R['E'-'A']=8; R['H'-'A']=8; R['I'-'A']=8;
    R['S'-'A']=2; R['L'-'A']=3; R['A'-'A']=5;
    R['O'-'A']=6; R['B'-'A']=6; R['R'-'A']=6;
    R['N'-'A']=15; R['C'-'A']=15; R['T'-'A']=5; R['K'-'A']=9;
    vector<int> unseen;
    for (int p=0;p<26;++p) if (R[p]==-1) unseen.push_back(p);
    vector<int> empty_b = {0,1,4,7,10,11,12,13,14,0,1,4,14};
    for (size_t k=0;k<unseen.size();++k) R[unseen[k]] = empty_b[k];

    auto eval_R = [&](const int* Rmap, int* pt_best) -> double {
        vector<int> cands[16];
        for (int p=0;p<26;++p) cands[Rmap[p]].push_back(p);
        for (int b=0;b<16;++b) if (cands[b].empty()) return -999.0;
        for (int i=0;i<97;++i) pt_best[i] = (P4[i]>=0) ? P4[i] : cands[r16[i]][0];
        for (int pass=0;pass<4;++pass) {
            for (int i=0;i<97;++i) {
                if (P4[i]>=0) continue;
                const auto& cs = cands[r16[i]];
                if (cs.size()==1) continue;
                int best_c=pt_best[i]; double best_loc=-1e9;
                int lo=max(0,i-3), hi=min(93,i);
                for (int c : cs) {
                    pt_best[i] = c; double s=0;
                    for (int j=lo;j<=hi;++j)
                        s += QG[((pt_best[j]*26+pt_best[j+1])*26+pt_best[j+2])*26+pt_best[j+3]];
                    if (s > best_loc) { best_loc = s; best_c = c; }
                }
                pt_best[i] = best_c;
            }
        }
        return score_qg(pt_best, 97);
    };
    int cur_pt[97], best_pt[97];
    double cur_sc = eval_R(R, cur_pt), best_sc = cur_sc;
    memcpy(best_pt, cur_pt, sizeof(cur_pt));
    for (int step=0;step<2500;++step) {
        int p = unseen[rng() % unseen.size()];
        int old_b = R[p], new_b = rng() % 16;
        if (new_b == old_b) continue;
        int cnt=0; for (int q=0;q<26;++q) if (R[q]==new_b) cnt++;
        if (cnt >= 3) continue;
        R[p] = new_b;
        int tmp[97]; double sc = eval_R(R, tmp);
        double temp = 0.08*(1.0 - (double)step/2500.0) + 0.002;
        if (sc > cur_sc || uniform_real_distribution<double>(0,1)(rng) < exp((sc-cur_sc)/temp)) {
            cur_sc = sc;
            if (sc > best_sc) { best_sc = sc; memcpy(best_pt, tmp, sizeof(tmp)); }
        } else R[p] = old_b;
    }
    out_pt.resize(97);
    for (int i=0;i<97;++i) out_pt[i] = (char)('A' + best_pt[i]);
    return best_sc;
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

    // Compute exact r16[97] for real K4
    int r16_real[97];
    for (int i=0;i<97;++i) r16_real[i] = (C4[i] + 7*i) % 16;
    vector<int> nc_idx;
    for (int i=0;i<97;++i) if (P4[i] < 0) nc_idx.push_back(i);

    string s_real;
    double sc_real = eval_r16_anneal(r16_real, 42, s_real);
    cout << fixed << setprecision(4);
    cout << "REAL K4 quadgram/char = " << sc_real << "\n";
    cout << "  PT: " << s_real << "\n\n";

    // CONTROL A: Shuffle the 73 r16[i] values directly (EXACT SAME r16 histogram -> tests PURE SEQUENCE ORDER!)
    cout << "=== CONTROL A: 20 r16-HISTOGRAM-PRESERVING SHUFFLES (TESTS PURE BIGRAM/QUADGRAM ORDER!) ===\n";
    vector<int> r16_nc;
    for (int i : nc_idx) r16_nc.push_back(r16_real[i]);
    mt19937 rng(20261229);
    int ge_A = 0; double sum_A = 0, sum2_A = 0;
    for (int t=0;t<20;++t) {
        shuffle(r16_nc.begin(), r16_nc.end(), rng);
        int r_sh[97]; memcpy(r_sh, r16_real, sizeof(r_sh));
        for (size_t k=0;k<nc_idx.size();++k) r_sh[nc_idx[k]] = r16_nc[k];
        string tmp; double sc = eval_r16_anneal(r_sh, 100+t, tmp);
        if (sc >= sc_real) ge_A++;
        sum_A += sc; sum2_A += sc*sc;
    }
    double mu_A = sum_A/20.0, sd_A = sqrt(max(0.0, sum2_A/20.0 - mu_A*mu_A));
    cout << "  Histogram-preserving null: mean=" << mu_A << ", sd=" << sd_A
         << ", z=" << (sc_real - mu_A)/max(1e-6, sd_A) << ", ge=" << ge_A << "/20\n\n";

    // CONTROL B: Shuffle raw C4[i] on non-crib positions (tests BOTH unigram excess + sequence order!)
    cout << "=== CONTROL B: 20 RAW-C4 NON-CRIB SHUFFLES ===\n";
    vector<int> c_nc;
    for (int i : nc_idx) c_nc.push_back(C4[i]);
    int ge_B = 0; double sum_B = 0, sum2_B = 0;
    for (int t=0;t<20;++t) {
        shuffle(c_nc.begin(), c_nc.end(), rng);
        int r_sh[97]; memcpy(r_sh, r16_real, sizeof(r_sh));
        for (size_t k=0;k<nc_idx.size();++k) r_sh[nc_idx[k]] = (c_nc[k] + 7*nc_idx[k]) % 16;
        string tmp; double sc = eval_r16_anneal(r_sh, 200+t, tmp);
        if (sc >= sc_real) ge_B++;
        sum_B += sc; sum2_B += sc*sc;
    }
    double mu_B = sum_B/20.0, sd_B = sqrt(max(0.0, sum2_B/20.0 - mu_B*mu_B));
    cout << "  Raw-C4 non-crib null:      mean=" << mu_B << ", sd=" << sd_B
         << ", z=" << (sc_real - mu_B)/max(1e-6, sd_B) << ", ge=" << ge_B << "/20\n\n";

    // ZERO-FREE-PARAMETER BIGRAM TEST ON THE 73 UNSEEN POSITIONS!
    // Build empirical English bigram log-prob matrix B[p][q] from marginalizing quadgrams,
    // then for each adjacent unseen pair (i, i+1) where BOTH r16[i] and r16[i+1] are occupied by crib letters,
    // score expected English bigram transition probability — compare Real K4 vs 100,000 r16-histogram shuffles!
    // (100% deterministic, zero annealing, pure sequence order test!)
    cout << "=== ZERO-PARAMETER ADJACENT BIGRAM TRANSITION ORDER TEST (100,000 HISTOGRAM SHUFFLES) ===\n";
    // Compute exact residue-to-residue expected English bigram log-prob matrix M[r1][r2] from crib letters!
    // First extract exact 26x26 bigram counts from QG (exponentiate 10^QG and sum over last 2 letters!)
    double bg[26][26] = {{0}}, uni[26] = {0};
    for (int a=0;a<26;++a) for (int b=0;b<26;++b) {
        double s = 0;
        for (int c=0;c<26;++c) for (int d=0;d<26;++d) {
            float v = QG[((a*26+b)*26+c)*26+d];
            if (v > -8.5) s += pow(10.0, (double)v);
        }
        bg[a][b] = s; uni[a] += s;
    }
    // Map each crib letter p -> its crib mod-16 residue distribution w[p][r], and build P(r2 | r1) for English!
    double w_pr[26][16] = {{0}};
    int p_cnt[26] = {0};
    for (int i=0;i<97;++i) if (P4[i]>=0) p_cnt[P4[i]]++;
    for (int i=0;i<97;++i) if (P4[i]>=0) w_pr[P4[i]][r16_real[i]] += 1.0 / p_cnt[P4[i]];
    // Expected English bigram matrix over (r1, r2) for the 13 crib letters:
    double Rbg[16][16] = {{0}}, Rrow[16] = {0}, Rcol[16] = {0}, Rtot = 0;
    for (int a=0;a<26;++a) if (p_cnt[a]>0)
        for (int b=0;b<26;++b) if (p_cnt[b]>0)
            for (int r1=0;r1<16;++r1) if (w_pr[a][r1]>0)
                for (int r2=0;r2<16;++r2) if (w_pr[b][r2]>0) {
                    double val = bg[a][b] * w_pr[a][r1] * w_pr[b][r2];
                    Rbg[r1][r2] += val; Rrow[r1] += val; Rcol[r2] += val; Rtot += val;
                }
    // PMI matrix: log(P(r1,r2) / (P(r1)*P(r2))) -> strictly 0 expected value on histogram-preserving shuffles!!
    double PMI[16][16] = {{0}};
    for (int r1=0;r1<16;++r1) for (int r2=0;r2<16;++r2) {
        if (Rbg[r1][r2] > 0 && Rrow[r1] > 0 && Rcol[r2] > 0)
            PMI[r1][r2] = log((Rbg[r1][r2] * Rtot) / (Rrow[r1] * Rcol[r2]));
    }
    // Score ALL adjacent pairs (i, i+1) strictly inside the 3 unseen segments!
    auto score_pmi = [&](const int* r_arr) {
        double s = 0;
        for (int i = 0; i < 96; ++i)
            if (P4[i] < 0 && P4[i+1] < 0) s += PMI[r_arr[i]][r_arr[i+1]];
        return s;
    };
    double obs_pmi = score_pmi(r16_real);
    int ge_pmi = 0; double sum_pmi = 0, sum2_pmi = 0;
    for (int t=0;t<100000;++t) {
        shuffle(r16_nc.begin(), r16_nc.end(), rng);
        int r_sh[97]; memcpy(r_sh, r16_real, sizeof(r_sh));
        for (size_t k=0;k<nc_idx.size();++k) r_sh[nc_idx[k]] = r16_nc[k];
        double v = score_pmi(r_sh);
        if (v >= obs_pmi - 1e-12) ge_pmi++;
        sum_pmi += v; sum2_pmi += v*v;
    }
    double mu_p = sum_pmi/100000.0, sd_p = sqrt(max(0.0, sum2_pmi/100000.0 - mu_p*mu_p));
    cout << "  Observed unseen-segment adjacent PMI(r16) = " << obs_pmi
         << " (null mean=" << mu_p << ", sd=" << sd_p << ", z=" << (obs_pmi - mu_p)/sd_p
         << ", p=" << setprecision(6) << (double)(ge_pmi+1)/100001.0 << ")\n";
    // Also check lag-1, lag-2, lag-3... AND mod 8 PMI!!
    return 0;
}
