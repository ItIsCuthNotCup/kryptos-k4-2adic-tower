#!/usr/bin/env python3
"""
Deterministic, zero-dependency verification script backing all segment splits,
zero-frequency majority-bucket tests (coll5 and all8 — NO post-hoc prim6),
negative controls (KA, wrong sign, raw C%8, K1-K3), synthetic positive controls
(SYNTH A-E), and full m=2..80 top-15 table for Kryptos K4.
"""
import math, random
from collections import Counter, defaultdict
from fractions import Fraction

K4 = "OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR"
KA_ALPH = "KRYPTOSABCDEFGHIJLMNQUVWXZ"
KA_POS = {ch: i for i, ch in enumerate(KA_ALPH)}

K1_CT = "EMUFPHZLRFAXYUSDJKZLDKRNSHGNFIVJYQTQUXQBQVYUVLLTREVJYQTMKYRDMFD"
K1_PT = "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHTLIESTHENUANCEOFIQLUSION"
K2_CT = "VFPJUDEEHZWETZYVGWHKKQETGFQJNCEGGWHKKDQMCPFQZDQMMIAGPFXHQRLGTIMVMZJANQLVKQEDAGDVFRPJUNGEUNAQZGZLECGYUXUEENJTBJLBQCRTBJDFHRRYIZETKZEMVDUFKSJHKFWHKUWQLSZFTIHHDDDUVHDWKBFUFPWNTDFIYCUQZEREEVLDKFEZMOQQJLTTUGSYQPFEUNLAVIDXFLGGTEZFKZBSFDQVGOGIPUFXHHDRKFFHQNTGPUAECNUVPDJMQCLQUMUNEDFQELZZVRRGKFFVOEEXBDMVPNFQXEZLGREDNQFMPNZGLFLPMRJQYALMGNUVPDXVKPDQUMEBEDMHDAFMJGZNUPLGEWJLLAETG"
K2_PT = "ITWASTOTALLYINVISIBLEHOWSTHATPOSSIBLETHEYUSEDTHEEARTHSMAGNETICFIELDXTHEINFORMATIONWASGATHEREDANDTRANSMITTEDUNDERGRUUNDTOANUNKNOWNLOCATIONXDOESLANGLEYKNOWABOUTTHISTHEYSHOULDITSBURIEDOUTTHERESOMEWHEREXWHOKNOWSTHEEXACTLOCATIONONLYWWTHISWASHISLASTMESSAGEXTHIRTYEIGHTDEGREESFIFTYSEVENMINUTESSIXPOINTFIVESECONDSNORTHSEVENTYSEVENDEGREESEIGHTMINUTESFORTYFOURSECONDSWESTXIDBYROWS"
K3_CT = "ENDYAHROHNLSRHEOCPTEOIBIDYSHNAIACHTNREYULDSLLSLLNOHSNOSMRWXMNETPRNGATIHNRARPESLNNELEBLPIIACAEWMTWNDITEENRAHCTENEUDRETNHAEOETFOLSEDTIWENHAEIOYTEYQHEENCTAYCREIFTBRSPAMHHEWENATAMATEGYEERLBTEEFOASFIOTUETUAEOTOARMAEERTNRTIBSEDDNIAAHTTMSTEWPIEROAGRIEWFEBAECTDDHILCEIHSITEGOEAOSDDRYDLORITRKLMLEHAGTDHARDPNEOHMGFMFEUHEECDMRIPFEIMEHNLSSTTRTVDOHW"
K3_PT = "SLOWLYDESPARATLYSLOWLYTHEREMAINSOFPASSAGEDEBRISTHATENCUMBEREDTHELOWERPARTOFTHEDOORWAYWASREMOVEDWITHTREMBLINGHANDSIMADEATINYBREACHINTHEUPPERLEFTCORNERANDTHENWIDENINGTHEHOLEALITTLEIINSERTEDTHECANDLEANDPEEREDINTHEHOTAIRESCAPINGFROMTHECHAMBERCAUSEDTHEFLAMETOFLECKERBUTPRESENTLYDETAILSOFTHEROOMWITHINEMERGEDFROMTHEMISTXCANYOUSEEANYTHINGQ"

ENG = [8.2, 1.5, 2.8, 4.3, 12.7, 2.2, 2.0, 6.1, 7.0, 0.15, 0.8, 4.0, 2.4,
       6.7, 7.5, 1.9, 0.10, 6.0, 6.3, 9.1, 2.8, 1.0, 2.4, 0.15, 2.0, 0.07]

C = [ord(c) - 65 for c in K4]
P = [-1] * 97
for k, ch in enumerate("EASTNORTHEAST"): P[21 + k] = ord(ch) - 65
for k, ch in enumerate("BERLINCLOCK"):   P[63 + k] = ord(ch) - 65

by_p = defaultdict(list)
for i in range(97):
    if P[i] >= 0: by_p[P[i]].append(i)
non_crib = [i for i in range(97) if P[i] < 0]

def exact_moments_for_mults(m, mults):
    """Exact analytical mean and SD of sum_p (k_p - U_{k_p}) under i.i.d. Uniform(m) residues.
    Uses exact rational arithmetic (Fraction) so zero floating-point cancellation occurs."""
    mean_q = Fraction(0)
    var_q = Fraction(0)
    m_f = Fraction(m)
    r1 = Fraction(m - 1, m)
    r2 = Fraction(m - 2, m) if m >= 2 else Fraction(0)
    for k in mults:
        if k <= 1:
            continue
        p1 = r1 ** k
        p2 = r2 ** k
        ey = m_f * p1  # E[empty buckets]
        ex = Fraction(k) - m_f + ey  # E[k - occupied buckets]
        vy = m_f * p1 + m_f * (m_f - 1) * p2 - ey * ey
        mean_q += ex
        var_q += vy
    return float(mean_q), math.sqrt(float(var_q))

def exact_moments(m):
    # K4 crib multiplicities: 7 pairs (k=2) + 2 triples (k=3) -> E = 13/m - 2/m^2
    return exact_moments_for_mults(m, [2]*7 + [3]*2)

def pearson(x, y):
    mx, my = sum(x)/len(x), sum(y)/len(y)
    num = sum((a-mx)*(b-my) for a, b in zip(x, y))
    dx = sum((a-mx)**2 for a in x)
    dy = sum((b-my)**2 for b in y)
    return num / math.sqrt(dx * dy) if dx > 0 and dy > 0 else 0.0

def seg_r(seq, idxs, crib_map, m, b):
    bp = defaultdict(list)
    for i, p in crib_map.items(): bp[p].append(i)
    pred = [0.0] * m
    for p, pos in bp.items():
        w = ENG[p] / len(pos)
        for i in pos: pred[(seq[i] + b * i) % m] += w
    obs = [0.0] * m
    cmod = [sum(1 for i in idxs if seq[i] % m == r) for r in range(m)]
    imod = [sum(1 for i in idxs if (b * i) % m == r) for r in range(m)]
    for i in idxs: obs[(seq[i] + b * i) % m] += 1.0
    expv = [sum(cmod[(r - k) % m] * imod[k] for k in range(m)) / len(idxs) for r in range(m)]
    exc = [obs[r] - expv[r] for r in range(m)]
    return pearson(pred, exc)

k4_cribs = {i: P[i] for i in range(97) if P[i] >= 0}

print("=== 1. ZERO-FREQUENCY-TABLE UNBIASED MAJORITY-BUCKET CONTROLS (NO POST-HOC CHERRY-PICKING) ===")
# coll5: strictly the 5 mod-16 buckets containing an actual repeated-letter crib collision (S=2, L=3, O=6, E=8, N=15)
coll5 = {2, 3, 6, 8, 15}
coll5_opp = {(r + 8) % 16 for r in coll5}
# all8: all 8 crib-majority mod-16 halves across every (r, r+8) pair (partitioning all 73 non-crib chars!)
all8 = {2, 3, 5, 6, 8, 9, 12, 15}
all8_opp = {(r + 8) % 16 for r in all8}

segs = [
    ("Seg 1 [0..20]",   list(range(0, 21))),
    ("Seg 2 [34..62]",  list(range(34, 63))),
    ("Seg 3 [74..96]",  list(range(74, 97))),
    ("ALL 73 non-crib", non_crib),
]

for label, S_pos, S_neg in [("coll5 (exact crib-collision buckets)", coll5, coll5_opp),
                            ("all8  (all 8 crib-majority halves) ", all8, all8_opp)]:
    print(f"\n-- {label}: pos={sorted(S_pos)} vs opp={sorted(S_neg)} --")
    for name, idxs in segs:
        np_ = sum(1 for i in idxs if (C[i] + 7 * i) % 16 in S_pos)
        nn_ = sum(1 for i in idxs if (C[i] + 7 * i) % 16 in S_neg)
        tot = np_ + nn_
        p_bin = sum(math.comb(tot, k) for k in range(np_, tot + 1)) / (2 ** tot)
        print(f"  {name:16s} (n={len(idxs):2d}): pos={np_:2d} vs opp={nn_:2d} (1-sided Binom p={p_bin:.5f})")

print("\n=== 2. THREE-SEGMENT BLIND EXCESS CORRELATIONS (m=4, 8, 16) ===")
for name, idxs in segs:
    r4  = seg_r(C, idxs, k4_cribs, 4, 3)
    r8  = seg_r(C, idxs, k4_cribs, 8, 7)
    r16 = seg_r(C, idxs, k4_cribs, 16, 7)
    print(f"  {name:16s} (n={len(idxs):2d}): r4={r4:+.4f}, r8={r8:+.4f}, r16={r16:+.4f}")

print("\n=== 3. NEGATIVE CONTROLS ON K4 (WRONG ALPHABET / WRONG SIGN / RAW C) ===")
C_ka = [KA_POS[ch] for ch in K4]
for label, seq, m, b in [
    ("K4 AZ (C + 7i) mod 16 [TARGET]", C, 16, 7),
    ("K4 AZ (C + 7i) mod  8 [TARGET]", C,  8, 7),
    ("K4 KA (C + 7i) mod 16 [CTRL]  ", C_ka, 16, 7),
    ("K4 KA (C + 7i) mod  8 [CTRL]  ", C_ka,  8, 7),
    ("K4 KA (C +  i) mod  2 [CTRL]  ", C_ka,  2, 1),
    ("K4 AZ (C +  i) mod  8 [WRONG SIGN]", C, 8, 1),
    ("K4 AZ (C + 0i) mod  8 [RAW C] ", C,  8, 0),
]:
    indep = 24 - len(set((P[i], (seq[i] + b * i) % m) for i in k4_cribs))
    r = seg_r(seq, non_crib, k4_cribs, m, b)
    print(f"  {label:36s}: indep={indep:2d}/11, blind_r73={r:+.4f}")

print("\n=== 4. K1-K3 CONTROLS AND SYNTHETIC POSITIVE CONTROLS (SYNTH A-E) ===")
def eval_ctrl(name, ct_str, crib_map):
    seq = [ord(c) - 65 for c in ct_str]
    nc = [i for i in range(len(seq)) if i not in crib_map]
    n_indep = len(crib_map) - len(set(crib_map.values()))
    mults = list(Counter(crib_map.values()).values())
    best = (-1e9, 0, 0, 0)
    for m in range(2, 17):
        mu, sd = exact_moments_for_mults(m, mults)
        for b in range(m):
            indep = len(crib_map) - len(set((p, (seq[i] + b * i) % m) for i, p in crib_map.items()))
            z = (indep - mu) / sd
            if z > best[0]: best = (z, m, b, indep)
    z, m, b, indep = best
    r = seg_r(seq, nc, crib_map, m, b)
    # best 2-adic tower across b in 0..15
    best_t = (0, 0, 0, 0, 0)
    for bb in range(16):
        t = tuple(len(crib_map) - len(set((p, (seq[i] + bb * i) % mm) for i, p in crib_map.items())) for mm in (2,4,8,16))
        if sum(t) > sum(best_t[:4]): best_t = (*t, bb)
    print(f"  {name:38s}: best_z={z:5.2f} at (m={m:2d},b={b:2d}) [{indep}/{n_indep}], blind_r={r:+.4f} | best_tower={best_t[:4]} (b={best_t[4]})")

eval_ctrl("K4 REAL", K4, k4_cribs)
eval_ctrl("K1 REAL (63 chars, crib 21..33)", K1_CT, {i: ord(K1_PT[i])-65 for i in range(21, 34)})
eval_ctrl("K2 REAL (first 97, K4 crib idx)", K2_CT[:97], {i: ord(K2_PT[i])-65 for i in list(range(21,34))+list(range(63,74))})
eval_ctrl("K3 REAL (first 97, K4 crib idx)", K3_CT[:97], {i: ord(K3_PT[i])-65 for i in list(range(21,34))+list(range(63,74))})

synth_pt = "BETWEENSUBTLESHADINGAEASTNORTHEASTTHEABSENCEOFLIGHTLIESTHENUANCBERLINCLOCKTHEEARTHSMAGNETICFIELDX"
PT_S = [ord(c) - 65 for c in synth_pt]
rng = random.Random(12345)
perm = list(range(26)); rng.shuffle(perm)
eval_ctrl("SYNTH A: (perm[P] - 7i) mod 26", "".join(chr(65 + ((perm[PT_S[i]] - 7*i) % 26)) for i in range(97)), k4_cribs)
eval_ctrl("SYNTH B: (perm[P] + (i-1)%8) mod 26", "".join(chr(65 + ((perm[PT_S[i]] + ((i-1)%8)) % 26)) for i in range(97)), k4_cribs)
ct_C = "".join(chr(65 + ((perm[PT_S[i]] - 7*i) % 16) + (16 if ((perm[PT_S[i]] - 7*i) % 16 < 10 and rng.random() < 0.5) else 0)) for i in range(97))
eval_ctrl("SYNTH C: exact 4-bit (f(P)-7i) mod 16", ct_C, k4_cribs)
ct_D_list = []
rng_d = random.Random(12345)
for i in range(97):
    noise = 0 if rng_d.random() < 0.72 else rng_d.choice([-2, 2, 4, -4, 8])
    lo = (perm[PT_S[i]] - 7*i + noise) % 16
    hi = 16 if (lo < 10 and rng_d.random() < 0.5) else 0
    ct_D_list.append(chr(65 + lo + hi))
eval_ctrl("SYNTH D: noisy 4-bit (72% mod 16)", "".join(ct_D_list), k4_cribs)
rng_e = random.Random(20261229)
eval_ctrl("SYNTH E: mod-2 only (even key - i)", "".join(chr(65 + ((perm[PT_S[i]] + 2*rng_e.randrange(13) - i) % 26)) for i in range(97)), k4_cribs)

print("\n=== 5. TOP 15 MODELS OVER ALL 3,239 (m=2..80, b) USING EXACT 7-PAIR+2-TRIPLE z (hi >= 4) ===")
rows = []
for m in range(2, 81):
    mu, sd = exact_moments(m)
    for b in range(m):
        hi = 24 - len(set((P[i], (C[i] + b * i) % m) for i in k4_cribs))
        if hi >= 4:
            z = (hi - mu) / sd
            r = seg_r(C, non_crib, k4_cribs, m, b)
            rows.append((z, m, b, hi, r))
for z, m, b, hi, r in sorted(rows, reverse=True)[:15]:
    print(f"  m={m:2d}, b={b:2d}: indep={hi:2d}/11, z_exact={z:6.3f}, blind_r73={r:+.4f}")

print("\n=== 6. BEAN (2021) CYCLIC MOD-26 CRIB PAIR DISTANCE SUM ===")
pairs = [(p, pos[a], pos[b]) for p, pos in sorted(by_p.items()) for a in range(len(pos)) for b in range(a+1, len(pos))]
sd_bean = sum(min(abs(C[i]-C[j]) % 26, 26 - (abs(C[i]-C[j]) % 26)) for _, i, j in pairs)
print(f"  Cyclic mod-26 sum across 13 crib pairs = {sd_bean}")
