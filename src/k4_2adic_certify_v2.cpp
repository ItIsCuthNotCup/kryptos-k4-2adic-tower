#include <iostream>
#include <iomanip>
#include <vector>
#include <string>
#include <cmath>
#include <random>
#include <algorithm>
#include <numeric>
#include <cstring>
#include <cassert>

using namespace std;

// Official Kryptos K4 ciphertext (97 characters, CIA Headquarters, 1990)
const string K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR";
const string KA_ALPH = "KRYPTOSABCDEFGHIJLMNQUVWXZ";

// Standard English letter frequencies (percent) — fixed external prior, zero fitting to K4
const double ENG[26] = {
    8.2, 1.5, 2.8, 4.3, 12.7, 2.2, 2.0, 6.1, 7.0, 0.15, 0.8, 4.0, 2.4,
    6.7, 7.5, 1.9, 0.10, 6.0, 6.3, 9.1, 2.8, 1.0, 2.4, 0.15, 2.0, 0.07
};

int C_az[97], C_ka[97], ka_pos[26];
int P_crib[97];
vector<int> non_crib, by_p[26];
vector<pair<int,int>> pairs;

// Exact 11-DOF independent equivalence-class collisions (7 pairs + 2 triples: E, T)
inline int count_indep_hits(const int* seq, int m, int b, int idx_off = 0, int val_off = 0) {
    int hits = 0;
    for (int p = 0; p < 26; ++p) {
        const auto& pos = by_p[p];
        int sz = (int)pos.size();
        if (sz <= 1) continue;
        if (sz == 2) {
            int r0 = (seq[pos[0]] + val_off + b * (pos[0] + idx_off)) % m;
            int r1 = (seq[pos[1]] + val_off + b * (pos[1] + idx_off)) % m;
            if (r0 == r1) hits++;
        } else { // sz == 3 (E or T)
            int r0 = (seq[pos[0]] + val_off + b * (pos[0] + idx_off)) % m;
            int r1 = (seq[pos[1]] + val_off + b * (pos[1] + idx_off)) % m;
            int r2 = (seq[pos[2]] + val_off + b * (pos[2] + idx_off)) % m;
            if (r0 == r1 && r1 == r2) hits += 2;
            else if (r0 == r1 || r0 == r2 || r1 == r2) hits += 1;
        }
    }
    return hits;
}

// Exact analytical mean and SD of count_indep_hits under uniform residues mod m
// 7 independent pairs: E[Y]=1/m, Var[Y]=(1/m)(1-1/m)
// 2 independent triples: P(X=2)=1/m^2, P(X=1)=3(m-1)/m^2
//   => E[X] = 3/m - 1/m^2, E[X^2] = 3/m + 1/m^2, Var[X] = 3/m + 1/m^2 - E[X]^2
inline void exact_indep_moments(int m, double& mean_out, double& sd_out) {
    double inv = 1.0 / m;
    double inv2 = inv * inv;
    double e_pair = inv;
    double v_pair = inv * (1.0 - inv);
    double e_trip = 3.0 * inv - inv2;
    double v_trip = (3.0 * inv + inv2) - e_trip * e_trip;
    mean_out = 7.0 * e_pair + 2.0 * e_trip;
    sd_out = sqrt(7.0 * v_pair + 2.0 * v_trip);
}

double pearson(const double* x, const double* y, int n) {
    double mx = 0, my = 0;
    for (int i = 0; i < n; ++i) { mx += x[i]; my += y[i]; }
    mx /= n; my /= n;
    double num = 0, dx = 0, dy = 0;
    for (int i = 0; i < n; ++i) {
        double a = x[i] - mx, b = y[i] - my;
        num += a * b; dx += a * a; dy += b * b;
    }
    return (dx > 0 && dy > 0) ? num / sqrt(dx * dy) : 0.0;
}

// Strictly index-invariant uncentered cosine similarity for antisymmetric fine-bit differences
double cosine_sim(const double* x, const double* y, int n) {
    double num = 0, dx = 0, dy = 0;
    for (int i = 0; i < n; ++i) {
        num += x[i] * y[i]; dx += x[i] * x[i]; dy += y[i] * y[i];
    }
    return (dx > 0 && dy > 0) ? num / sqrt(dx * dy) : 0.0;
}

// Scale-invariant t-statistic for Pearson r with df = m - 2 (m >= 3)
inline double pearson_t(double r, int m) {
    if (m <= 2) return (r > 0 ? 1.0 : (r < 0 ? -1.0 : 0.0));
    double denom = max(1e-12, 1.0 - r * r);
    return r * sqrt((double)(m - 2) / denom);
}

// Blind 73-character excess Pearson r (and optional strictly invariant uncentered fine-bit cosine & 2^(m/2) dot sign-flip p)
double blind_r73(const int* seq, int m, int b, double* out_fine_cos = nullptr, double* out_dot_flip_p = nullptr,
                 int idx_off = 0, int val_off = 0) {
    double pred[81] = {0}, obs[81] = {0}, expv[81] = {0}, exc[81] = {0};
    int cmod[81] = {0}, imod[81] = {0};
    for (int p = 0; p < 26; ++p) {
        if (by_p[p].empty()) continue;
        double w = ENG[p] / by_p[p].size();
        for (int i : by_p[p]) pred[(seq[i] + val_off + b * (i + idx_off)) % m] += w;
    }
    for (int i : non_crib) {
        cmod[(seq[i] + val_off) % m]++;
        imod[(b * (i + idx_off)) % m]++;
        obs[(seq[i] + val_off + b * (i + idx_off)) % m] += 1.0;
    }
    for (int r = 0; r < m; ++r) {
        double s = 0;
        for (int k = 0; k < m; ++k) s += cmod[(r - k + m) % m] * imod[k];
        expv[r] = s / 73.0;
        exc[r] = obs[r] - expv[r];
    }
    if ((out_fine_cos || out_dot_flip_p) && (m % 2 == 0) && m >= 4) {
        int half = m / 2;
        double pf[40], ef[40];
        for (int r = 0; r < half; ++r) {
            pf[r] = pred[r] - pred[r + half];
            ef[r] = exc[r] - exc[r + half];
        }
        if (out_fine_cos) *out_fine_cos = cosine_sim(pf, ef, half);
        if (out_dot_flip_p && half <= 16) {
            double dot_obs = 0;
            for (int r = 0; r < half; ++r) dot_obs += pf[r] * ef[r];
            int total = 1 << half, ge = 0;
            for (int mask = 0; mask < total; ++mask) {
                double d = 0;
                for (int r = 0; r < half; ++r)
                    d += pf[r] * ef[r] * (((mask >> r) & 1) ? -1.0 : 1.0);
                if (d >= dot_obs - 1e-12) ge++;
            }
            *out_dot_flip_p = (double)ge / total;
        }
    }
    return pearson(pred, exc, m);
}

int main() {
    for (int i = 0; i < 26; ++i) ka_pos[KA_ALPH[i] - 'A'] = i;
    for (int i = 0; i < 97; ++i) {
        C_az[i] = K4[i] - 'A';
        C_ka[i] = ka_pos[C_az[i]];
        P_crib[i] = -1;
    }
    const string c1 = "EASTNORTHEAST", c2 = "BERLINCLOCK";
    for (int k = 0; k < (int)c1.size(); ++k) P_crib[21 + k] = c1[k] - 'A';
    for (int k = 0; k < (int)c2.size(); ++k) P_crib[63 + k] = c2[k] - 'A';
    for (int i = 0; i < 97; ++i) {
        if (P_crib[i] >= 0) by_p[P_crib[i]].push_back(i);
        else non_crib.push_back(i);
    }
    for (int p = 0; p < 26; ++p)
        for (size_t a = 0; a < by_p[p].size(); ++a)
            for (size_t b = a + 1; b < by_p[p].size(); ++b)
                pairs.push_back({by_p[p][a], by_p[p][b]});

    // Precompute exact 7-pair + 2-triple moments for m=2..80
    double mean_ex[81], sd_ex[81];
    for (int m = 2; m <= 80; ++m) exact_indep_moments(m, mean_ex[m], sd_ex[m]);

    // SELF-CHECK: Verify strict invariance under (0-based vs 1-based) x (A=0 vs A=1)
    double f16_00, p16_00, f16_10, p16_10, f16_01, p16_01, f16_11, p16_11;
    double r16_00 = blind_r73(C_az, 16, 7, &f16_00, &p16_00, 0, 0);
    double r16_10 = blind_r73(C_az, 16, 7, &f16_10, &p16_10, 1, 0);
    double r16_01 = blind_r73(C_az, 16, 7, &f16_01, &p16_01, 0, 1);
    double r16_11 = blind_r73(C_az, 16, 7, &f16_11, &p16_11, 1, 1);
    assert(fabs(r16_00 - r16_10) < 1e-12 && fabs(r16_00 - r16_01) < 1e-12 && fabs(r16_00 - r16_11) < 1e-12);
    assert(fabs(f16_00 - f16_10) < 1e-12 && fabs(f16_00 - f16_01) < 1e-12 && fabs(f16_00 - f16_11) < 1e-12);
    assert(fabs(p16_00 - p16_10) < 1e-12 && fabs(p16_00 - p16_01) < 1e-12 && fabs(p16_00 - p16_11) < 1e-12);
    for (int m : {2,4,8,16,32,64}) {
        int h0 = count_indep_hits(C_az, m, 7, 0, 0);
        assert(h0 == count_indep_hits(C_az, m, 7, 1, 0));
        assert(h0 == count_indep_hits(C_az, m, 7, 0, 1));
        assert(h0 == count_indep_hits(C_az, m, 7, 1, 1));
    }

    double f8_cos, p8_dot, f32_cos, p32_dot;
    double obs_r4  = blind_r73(C_az, 4,  3);
    double obs_r8  = blind_r73(C_az, 8,  7, &f8_cos, &p8_dot);
    double obs_r16 = r16_00;
    double obs_r32 = blind_r73(C_az, 32, 7, &f32_cos, &p32_dot);
    double obs_t8  = pearson_t(obs_r8, 8);
    double obs_t16 = pearson_t(obs_r16, 16);

    // Observed pre-specified scalar 2-adic tower scores for m in {2,4,8,16}
    double obs_sum_z_16 = 0; int obs_sum_h_16 = 0;
    for (int m : {2, 4, 8, 16}) {
        int h = count_indep_hits(C_az, m, 7);
        obs_sum_h_16 += h;
        obs_sum_z_16 += (h - mean_ex[m]) / sd_ex[m];
    }
    double obs_z16 = (count_indep_hits(C_az, 16, 7) - mean_ex[16]) / sd_ex[16];
    double obs_z32_23 = (count_indep_hits(C_az, 32, 23) - mean_ex[32]) / sd_ex[32];

    cout << fixed << setprecision(6);
    cout << "============================================================================\n";
    cout << "KRYPTOS K4 2-ADIC TOWER v2: M16-REMEDIATED 1,000,000-SHUFFLE CERTIFICATION\n";
    cout << "============================================================================\n";
    cout << "Invariance self-check (0/1-based x A=0/A=1): PASS (delta < 1e-12 on all stats)\n\n";
    cout << "OBSERVED K4 (EXACT 7-PAIR + 2-TRIPLE ANALYTICAL MOMENTS):\n";
    for (int m : {2, 4, 8, 16, 32, 64}) {
        int h = count_indep_hits(C_az, m, 7);
        double z = (h - mean_ex[m]) / sd_ex[m];
        cout << "  m=" << setw(2) << m << " (b= 7): indep=" << setw(2) << h
             << "/11, E_exact=" << mean_ex[m] << ", sd_exact=" << sd_ex[m] << ", z_exact=" << z << "\n";
    }
    cout << "  m=32 (b=23, alternate mod-32 lift of b=7 mod 16): indep=" << count_indep_hits(C_az, 32, 23)
         << "/11, z_exact=" << obs_z32_23 << "\n";
    cout << "  Pre-specified scalar 2-adic tower (m in {2,4,8,16}, b=7):\n";
    cout << "    sum_hits_16   = " << obs_sum_h_16 << " / 44\n";
    cout << "    sum_z_exact16 = " << obs_sum_z_16 << "\n";
    cout << "  Mod-13 / Mod-26 negative control (b=7): m=13 -> " << count_indep_hits(C_az, 13, 7)
         << "/11, m=26 -> " << count_indep_hits(C_az, 26, 7) << "/11\n";
    cout << "  KRYPTOS KA alphabet control (m=2,4,8,16, b=7): "
         << count_indep_hits(C_ka, 2, 7) << ", " << count_indep_hits(C_ka, 4, 7) << ", "
         << count_indep_hits(C_ka, 8, 7) << ", " << count_indep_hits(C_ka, 16, 7) << "\n\n";
    cout << "BLIND 73-CHAR EXCESS CORRELATIONS (STRICTLY INDEX-INVARIANT):\n";
    cout << "  m= 4 (b=3): r=" << obs_r4  << ", t=" << pearson_t(obs_r4, 4) << "\n";
    cout << "  m= 8 (b=7): r=" << obs_r8  << ", t=" << obs_t8  << " | fine_cos=" << f8_cos  << " (2^4 dot sign-flip p=" << p8_dot  << ")\n";
    cout << "  m=16 (b=7): r=" << obs_r16 << ", t=" << obs_t16 << " | fine_cos=" << f16_00  << " (2^8 dot sign-flip p=" << p16_00 << ")\n";
    cout << "  m=32 (b=7): r=" << obs_r32 << ", t=" << pearson_t(obs_r32, 32) << " | fine_cos=" << f32_cos << " (2^16 dot sign-flip p=" << p32_dot << ")\n\n";

    // =========================================================================
    // PART 1: 1,000,000 FULL-97 SHUFFLES FOR PRE-SPECIFIED SCALAR 2-ADIC TOWER
    //         Testing BOTH AZ and KA alphabets (32 slopes total per shuffle!)
    // =========================================================================
    const int N1 = 1000000;
    mt19937_64 rng(2026122902ULL);
    int sim_az[97], sim_ka[97];
    memcpy(sim_az, C_az, sizeof(sim_az));

    long long c_sumz_az = 0, c_sumz_azka = 0;
    long long c_sumh_az = 0, c_sumh_azka = 0;
    long long c_sumz_az_blind_r16 = 0, c_sumz_azka_blind_or = 0;
    long long c_m16_az = 0, c_m16_az_blind = 0, c_m16_azka = 0, c_m16_azka_blind = 0;

    for (int t = 0; t < N1; ++t) {
        shuffle(sim_az, sim_az + 97, rng);
        for (int i = 0; i < 97; ++i) sim_ka[i] = ka_pos[sim_az[i]];

        // Evaluate scalar 2-adic tower (m in {2,4,8,16}) over ALL b in 0..15 for AZ and KA
        double best_sz_az = -1e9, best_sz_ka = -1e9;
        int best_sh_az = 0, best_sh_ka = 0;
        int best_b_az = 0, best_b_ka = 0;
        for (int b = 0; b < 16; ++b) {
            int h2a = count_indep_hits(sim_az, 2, b & 1);
            int h4a = count_indep_hits(sim_az, 4, b & 3);
            int h8a = count_indep_hits(sim_az, 8, b & 7);
            int h16a = count_indep_hits(sim_az, 16, b);
            int sha = h2a + h4a + h8a + h16a;
            double sza = (h2a - mean_ex[2])/sd_ex[2] + (h4a - mean_ex[4])/sd_ex[4]
                       + (h8a - mean_ex[8])/sd_ex[8] + (h16a - mean_ex[16])/sd_ex[16];
            if (sha > best_sh_az) best_sh_az = sha;
            if (sza > best_sz_az) { best_sz_az = sza; best_b_az = b; }

            int h2k = count_indep_hits(sim_ka, 2, b & 1);
            int h4k = count_indep_hits(sim_ka, 4, b & 3);
            int h8k = count_indep_hits(sim_ka, 8, b & 7);
            int h16k = count_indep_hits(sim_ka, 16, b);
            int shk = h2k + h4k + h8k + h16k;
            double szk = (h2k - mean_ex[2])/sd_ex[2] + (h4k - mean_ex[4])/sd_ex[4]
                       + (h8k - mean_ex[8])/sd_ex[8] + (h16k - mean_ex[16])/sd_ex[16];
            if (shk > best_sh_ka) best_sh_ka = shk;
            if (szk > best_sz_ka) { best_sz_ka = szk; best_b_ka = b; }
        }
        if (best_sh_az >= obs_sum_h_16) c_sumh_az++;
        if (max(best_sh_az, best_sh_ka) >= obs_sum_h_16) c_sumh_azka++;
        if (best_sz_az >= obs_sum_z_16 - 1e-9) {
            c_sumz_az++;
            if (blind_r73(sim_az, 16, best_b_az) >= obs_r16 - 1e-9) c_sumz_az_blind_r16++;
        }
        if (max(best_sz_az, best_sz_ka) >= obs_sum_z_16 - 1e-9) {
            c_sumz_azka++;
            bool pass_b = false;
            if (best_sz_az >= obs_sum_z_16 - 1e-9) {
                if (blind_r73(sim_az, 8, best_b_az & 7) >= obs_r8 - 1e-9 ||
                    blind_r73(sim_az, 16, best_b_az) >= obs_r16 - 1e-9) pass_b = true;
            }
            if (!pass_b && best_sz_ka >= obs_sum_z_16 - 1e-9) {
                if (blind_r73(sim_ka, 8, best_b_ka & 7) >= obs_r8 - 1e-9 ||
                    blind_r73(sim_ka, 16, best_b_ka) >= obs_r16 - 1e-9) pass_b = true;
            }
            if (pass_b) c_sumz_azka_blind_or++;
        }

        // Single-modulus m=2..16 (135 AZ / 270 AZ+KA) using exact z and scale-invariant blind t-stat!
        double mz_az = -1e9, mz_ka = -1e9;
        int bma=0, bba=0, bmk=0, bbk=0;
        for (int m = 2; m <= 16; ++m) {
            for (int b = 0; b < m; ++b) {
                double za = (count_indep_hits(sim_az, m, b) - mean_ex[m]) / sd_ex[m];
                if (za > mz_az) { mz_az = za; bma = m; bba = b; }
                double zk = (count_indep_hits(sim_ka, m, b) - mean_ex[m]) / sd_ex[m];
                if (zk > mz_ka) { mz_ka = zk; bmk = m; bbk = b; }
            }
        }
        if (mz_az >= obs_z16 - 1e-9) {
            c_m16_az++;
            if (pearson_t(blind_r73(sim_az, bma, bba), bma) >= obs_t16 - 1e-9) c_m16_az_blind++;
        }
        if (max(mz_az, mz_ka) >= obs_z16 - 1e-9) {
            c_m16_azka++;
            const int* sptr = (mz_az >= mz_ka) ? sim_az : sim_ka;
            int mm = (mz_az >= mz_ka) ? bma : bmk;
            int bb = (mz_az >= mz_ka) ? bba : bbk;
            if (pearson_t(blind_r73(sptr, mm, bb), mm) >= obs_t16 - 1e-9) c_m16_azka_blind++;
        }
    }

    // =========================================================================
    // PART 2: 1,000,000 FROZEN-CRIB NON-CRIB SHUFFLES (ZERO CRIB LEAKAGE)
    // =========================================================================
    int sim_nc[97];
    memcpy(sim_nc, C_az, sizeof(sim_nc));
    vector<int> nc_vals(73);
    for (int k = 0; k < 73; ++k) nc_vals[k] = C_az[non_crib[k]];
    long long c_nc_r4 = 0, c_nc_r8 = 0, c_nc_r16 = 0, c_nc_r8_or_r16 = 0, c_nc_r8_and_r16 = 0, c_nc_f16_cos = 0;
    for (int t = 0; t < N1; ++t) {
        shuffle(nc_vals.begin(), nc_vals.end(), rng);
        for (int k = 0; k < 73; ++k) sim_nc[non_crib[k]] = nc_vals[k];
        double r4 = blind_r73(sim_nc, 4, 3);
        double r8 = blind_r73(sim_nc, 8, 7);
        double f16c = 0;
        double r16 = blind_r73(sim_nc, 16, 7, &f16c);
        bool g8 = (r8 >= obs_r8 - 1e-9);
        bool g16 = (r16 >= obs_r16 - 1e-9);
        if (r4 >= obs_r4 - 1e-9) c_nc_r4++;
        if (g8) c_nc_r8++;
        if (g16) c_nc_r16++;
        if (g8 || g16) c_nc_r8_or_r16++;
        if (g8 && g16) c_nc_r8_and_r16++;
        if (f16c >= f16_00 - 1e-9) c_nc_f16_cos++;
    }

    // =========================================================================
    // PART 3: 100,000 FULL-97 SHUFFLES OVER ALL 3,239 MODELS (m=2..80, AZ)
    //         Using EXACT z_exact AND SCALE-INVARIANT blind t-stat!
    // =========================================================================
    const int N2 = 100000;
    long long c80_hi6 = 0, c80_hi6_t = 0;
    long long c80_hi4 = 0, c80_hi4_t = 0;
    long long c80_any = 0, c80_any_t = 0;
    for (int t = 0; t < N2; ++t) {
        shuffle(sim_az, sim_az + 97, rng);
        double mz6 = -1e9, mz4 = -1e9, mza = -1e9;
        int m6=0,b6=0, m4=0,b4=0, ma=0,ba=0;
        for (int m = 2; m <= 80; ++m) {
            for (int b = 0; b < m; ++b) {
                int hi = count_indep_hits(sim_az, m, b);
                double z = (hi - mean_ex[m]) / sd_ex[m];
                if (z > mza) { mza = z; ma = m; ba = b; }
                if (hi >= 4 && z > mz4) { mz4 = z; m4 = m; b4 = b; }
                if (hi >= 6 && z > mz6) { mz6 = z; m6 = m; b6 = b; }
            }
        }
        if (mz6 >= obs_z16 - 1e-9) {
            c80_hi6++;
            if (pearson_t(blind_r73(sim_az, m6, b6), m6) >= obs_t16 - 1e-9) c80_hi6_t++;
        }
        if (mz4 >= obs_z16 - 1e-9) {
            c80_hi4++;
            if (pearson_t(blind_r73(sim_az, m4, b4), m4) >= obs_t16 - 1e-9) c80_hi4_t++;
        }
        if (mza >= obs_z16 - 1e-9) {
            c80_any++;
            if (pearson_t(blind_r73(sim_az, ma, ba), ma) >= obs_t16 - 1e-9) c80_any_t++;
        }
    }

    auto ps = [](long long k, long long N) { return (double)(k + 1) / (double)(N + 1); };

    cout << "============================================================================\n";
    cout << "A. PRE-SPECIFIED SCALAR 2-ADIC TOWER (1,000,000 SHUFFLES, PHIPSON-SMYTH p)\n";
    cout << "============================================================================\n";
    cout << "  1. AZ only (16 slopes):  sum_hits>=34                      = " << c_sumh_az << "/" << N1 << " (p_PS=" << setprecision(7) << ps(c_sumh_az, N1) << ")\n";
    cout << "  2. AZ+KA  (32 slopes):   sum_hits>=34                      = " << c_sumh_azka << "/" << N1 << " (p_PS=" << ps(c_sumh_azka, N1) << ")\n";
    cout << "  3. AZ only (16 slopes):  sum_z_exact>=19.335               = " << c_sumz_az << "/" << N1 << " (p_PS=" << ps(c_sumz_az, N1) << ")\n";
    cout << "  4. AZ+KA  (32 slopes):   sum_z_exact>=19.335               = " << c_sumz_azka << "/" << N1 << " (p_PS=" << ps(c_sumz_azka, N1) << ")\n";
    cout << "  5. AZ only:  sum_z_exact>=19.335 AND blind r16>=0.5586     = " << c_sumz_az_blind_r16 << "/" << N1 << " (p_PS=" << ps(c_sumz_az_blind_r16, N1) << ")\n";
    cout << "  6. AZ+KA:    sum_z_exact>=19.335 AND blind(r8 OR r16)      = " << c_sumz_azka_blind_or << "/" << N1 << " (p_PS=" << ps(c_sumz_azka_blind_or, N1) << ")\n\n";

    cout << "============================================================================\n";
    cout << "B. SINGLE-MODULUS LOOK-ELSEWHERE (EXACT z & SCALE-INVARIANT BLIND t-STAT)\n";
    cout << "============================================================================\n";
    cout << "  1. m=2..16 (135 AZ):           max_z>=6.099                = " << c_m16_az << "/" << N1 << " (p_PS=" << ps(c_m16_az, N1) << ")\n";
    cout << "     m=2..16 (135 AZ) + t_blind: max_z>=6.099 & t>=t16       = " << c_m16_az_blind << "/" << N1 << " (p_PS=" << ps(c_m16_az_blind, N1) << ")\n";
    cout << "  2. m=2..16 (270 AZ+KA):        max_z>=6.099                = " << c_m16_azka << "/" << N1 << " (p_PS=" << ps(c_m16_azka, N1) << ")\n";
    cout << "     m=2..16 (270 AZ+KA) + t:    max_z>=6.099 & t>=t16       = " << c_m16_azka_blind << "/" << N1 << " (p_PS=" << ps(c_m16_azka_blind, N1) << ")\n";
    cout << "  3. m=2..80 (3,239 AZ, hi>=6):  max_z>=6.099                = " << c80_hi6 << "/" << N2 << " (p_PS=" << ps(c80_hi6, N2) << ")\n";
    cout << "     m=2..80 (3,239 AZ, hi>=6)+t:max_z>=6.099 & t>=t16       = " << c80_hi6_t << "/" << N2 << " (p_PS=" << ps(c80_hi6_t, N2) << ")\n";
    cout << "  4. m=2..80 (3,239 AZ, hi>=4):  max_z>=6.099                = " << c80_hi4 << "/" << N2 << " (p_PS=" << ps(c80_hi4, N2) << ")\n";
    cout << "     m=2..80 (3,239 AZ, hi>=4)+t:max_z>=6.099 & t>=t16       = " << c80_hi4_t << "/" << N2 << " (p_PS=" << ps(c80_hi4_t, N2) << ")\n";
    cout << "  5. m=2..80 (3,239 AZ, ANY hi): max_z>=6.099                = " << c80_any << "/" << N2 << " (p_PS=" << ps(c80_any, N2) << ")\n";
    cout << "     m=2..80 (3,239 AZ, ANY hi)+t:max_z>=6.099 & t>=t16      = " << c80_any_t << "/" << N2 << " (p_PS=" << ps(c80_any_t, N2) << ")\n\n";

    cout << "============================================================================\n";
    cout << "C. FROZEN-CRIB 73-CHAR BLIND HOLDOUT (1,000,000 NON-CRIB-ONLY SHUFFLES)\n";
    cout << "============================================================================\n";
    cout << "  1. P(blind r4  >= 0.9432)      = " << c_nc_r4 << "/" << N1 << " (p_PS=" << ps(c_nc_r4, N1) << ")\n";
    cout << "  2. P(blind r8  >= 0.7907)      = " << c_nc_r8 << "/" << N1 << " (p_PS=" << ps(c_nc_r8, N1) << ")\n";
    cout << "  3. P(blind r16 >= 0.5586)      = " << c_nc_r16 << "/" << N1 << " (p_PS=" << ps(c_nc_r16, N1) << ")\n";
    cout << "  4. P(blind r8 OR r16)          = " << c_nc_r8_or_r16 << "/" << N1 << " (p_PS=" << ps(c_nc_r8_or_r16, N1) << ")\n";
    cout << "  5. P(blind r8 AND r16)         = " << c_nc_r8_and_r16 << "/" << N1 << " (p_PS=" << ps(c_nc_r8_and_r16, N1) << ")\n";
    cout << "  6. P(fine16_cos >= 0.447821)   = " << c_nc_f16_cos << "/" << N1 << " (p_PS=" << ps(c_nc_f16_cos, N1) << ") [strictly index-invariant]\n";
    return 0;
}
