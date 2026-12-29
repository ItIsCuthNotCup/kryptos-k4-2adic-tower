# CIA Kryptos K4: Blind-Validated 2-Adic Modular Collision Tower `(C_i + 7i) mod 2^k` & M10 Classical Eliminations

![2-Panel Visual Exhibit: Kryptos K4 2-Adic Modular Collision Tower and Blind 73-Character Non-Crib Holdout](exhibits/kryptos_k4_2adic_exhibit.png)

> **Scope Notice:** This repository **does NOT decrypt Kryptos K4**. K4's exact undisclosed encryption algorithm and remaining 73 plaintext characters remain unsolved (`UNK-001`). Originality is strictly capped at **`NOVELTY_UNVERIFIED`** (`UNK-002`: closed Kryptos mailing lists and Paradigm's private archive remain unread; `UNK-003`: independent external scholarly peer review pending).
>
> **Independent Audit Status:** **M16 Round 2 (`Id: NULL`) `PASS_WITH_CAVEATS`** (`6/6` Round 1 defects closed) · **`uncover` v4.0.0 Blood: `PASS_CUSTODY_INTACT` (`12/12`) · `ELIGIBLE_WITH_MANDATORY_CAVEATS` (`0` violations)**

---

## Overview

In standard `A=0..Z=25` arithmetic, CIA *Kryptos* K4's 24 officially confirmed crib letters (`EASTNORTHEAST` at 0-based `21..33`, `BERLINCLOCK` at `63..73` — 13 distinct letters, **11 independent degrees of freedom**: 7 pairs plus 2 triples `E`, `T`) exhibit a multi-level **2-adic modular collision tower** along `(C_i + 7i) mod 2^k` (`k = 1..6`), extending **Richard Bean's** (*HistoCrypt* 2021) crib-distance analysis (cyclic mod-26 sum `47`) and **Colin Patrick's** (`kryptosbot.com/crib-parity/`, Oct/Dec 2026) Lean-verified base mod-2 crib-parity alignment `(C_i + i) mod 2`.

This repository contains the complete byte-identical C++20/Python certification sources (`EVID-002`, `EVID-004`, `EVID-006`), canonical evidence (`EVID-001`, `EVID-008`), deterministic verification logs (`EVID-003`, `EVID-005`, `EVID-007`), one-command byte-for-byte verifier ([`scripts/reproduce_all.sh`](scripts/reproduce_all.sh)), forensic dossier with 10-mystery feasibility triage ([`DOSSIER.md`](DOSSIER.md)), timestamped prior-art audit ([`PRIOR_ART.md`](PRIOR_ART.md)), independent M16 peer-review audit log ([`audits/M16_PEER_REVIEW.md`](audits/M16_PEER_REVIEW.md)), and [`uncover`](https://github.com/ItIsCuthNotCup/uncover-anything) v4.0.0 Blood custody & publication-gate receipts.

---

## Key Verified Results

| Metric / Test | Observed Result | Statistical Bound / Controls |
| :--- | :--- | :--- |
| **2-Adic Tower `(C_i + 7i) mod 2^k` (`m = 2, 4, 8, 16, 32, 64`)** | 11-DOF hits **`11, 9, 8, 6, 4*, 3`** (13-pair `13, 11, 9, 7, 5, 4`); `#1` of `3,239` (`hi >= 4`) at `(m=16, b=7)`, `z_exact = 6.099249` | Exact 7-pair+2-triple null `E = 13/m - 2/m^2`; `m=13, 26 -> 0/11`; `KA -> 6, 3, 2, 1`; `*m=32` tied with alternate lift `b=23` (`4/11`) |
| **Pre-Specified 4-Level Tower (`m ∈ {2, 4, 8, 16}`, `b = 7`)** | `sum_hits_16 = 34/44`, `sum_z_exact16 = 19.335119` | `1,000,000`-shuffle Phipson-Smyth: **`6/1M` (`p_PS = 7.0×10⁻⁶`)** over `AZ`; **`11/1M` (`p_PS = 1.2×10⁻⁵`)** over `AZ+KA` |
| **Blind 73-Character Holdout (Unseen `[0..20]`, `[34..62]`, `[74..96]`)** | `r4 = +0.9432`, `r8 = +0.7907`, `r16 = +0.5586`; 4-way index invariance `delta < 10⁻¹²` | Frozen-crib 1M shuffles: `r4 p_PS = 0.0325`, **`r8 p_PS = 0.0126`**, **`r16 p_PS = 0.0173`**, **`r8 AND r16 p_PS = 0.0022`** |
| **Joint Tower + Blind Holdout (`AZ+KA`, 1M Shuffles)** | `sum_z_exact >= 19.335` **AND** `blind(r8 OR r16)` | **`0 / 1,000,000` (`p_PS = 1.0×10⁻⁶`)** (replicated `0/500k` under fresh `xoshiro256**`) |
| **Fine Bit-3 & Bit-4 Cosines (Strictly Index-Invariant)** | `fine16_cos = +0.447821`; `fine32_cos = +0.064939` | `fine16`: exact `2^8` sign-flip `p = 0.027344`, **unconditioned 1M shuffle `p_PS = 0.114151`**; `fine32`: `p = 0.3633` (noise floor) |
| **3 Disjoint Unseen Segments & Zero-Freq-Table Buckets** | All 3 segments positive at `m = 4, 8, 16`; `coll5 = 30 vs 18`, `all8 = 42 vs 31` | `Seg 1 [0..20]`, `Seg 2 [34..62]`, `Seg 3 [74..96]` all positive; 1-sided Binom `coll5 p = 0.05570`, `all8 p = 0.12082` |
| **Wide `m = 2..80` Scale-Invariant Blind `t`-Stat (`3,239` `AZ`, `100k`)** | `hi >= 6`: `4/100k`; `hi >= 4`: `151/100k`; `ANY hi`: `536/100k` (single `argmax`) | `p_PS = 5.0×10⁻⁵`, `0.001520`, `0.005370` (challenger apples-to-apples `EXISTS (m,b)` on `ANY hi` = **`1,147/100k`, `p_PS = 0.01148`**) |
| **M10 Classical Eliminations (`130,403` KWs, `d = 0`, `4/4` E2E PASS)** | `13` periods algebraically impossible; `0` hits across `11` open Quagmire periods (incl. `P=22`, `>=1` fixed alphabet in `{AZ, KA}` or `KW/KW`); `P=26` (`39,904` crib-consistent configs, `0` with covered `IC >= 0.060`, max `0.05714`) | `0/244,505,625` exact CTAK (`L=1..25`, `0` within 2 misses); `0/88,022,025` exact PTAK (`L=1..9`, `0` within 1 miss; `640/640` challenger stress tests PASS) |
| **Secondary Companion Audit: Voynich `ZL3b` Singulions** | Herbal Q1–7: `16/47` (`16/46` excl. `f1`) cross-scribe/Currier A↔B (`3.26×` TF-IDF drop); Q13 (`n=4`) & Q20 (`n=5`, `n=4`) monotonic `int > diag > ext` & `conf > ext` | Refutes Nick Pelling's Dec 6, 2026 "BSAAFU" premise (`src/voynich_singulion_check.py`; small-sample caveats `n=4, 5` explicit) |

---

## Mandatory Caveats & Open Unknowns

1. **K4 Remains Unsolved (`UNK-001`):** Detecting the 2-adic modular tower and blind 73-character excess distribution establishes a statistical constraint on K4's ciphertext (synthetic controls `SYNTH A–E` indicate wraparound-suppressing small-amplitude or 4-bit-preserving behavior if `H1` holds), but **does NOT decrypt K4**. `H2_NULL` (statistical chance) remains an open competing hypothesis until the encryption method is revealed.
2. **Originality Strictly `NOVELTY_UNVERIFIED` (`UNK-002`, `UNK-003`):** Closed Kryptos mailing-list archives, private Discord servers, and Paradigm's private Sanborn archive (`$962,500`, Nov 2025) were not read, and external scholarly peer review has not yet occurred.
3. **Key Narrowed Statistical Caveats:** Unconditioned 1M frozen-crib `fine16_cos` is `p_PS = 0.114151` (vs. exact `2^8` sign-flip `p = 0.027344`); `(m=32, b=23)` ties `b=7` at `4/11`; zero-frequency-table majority splits are `coll5 = 30 vs 18` (`p = 0.05570`) and `all8 = 42 vs 31` (`p = 0.12082`), with modest, small-amplitude blind excess across all three disjoint unseen segments; secondary `m=2..80 (ANY hi)` single-argmax `p_PS = 0.00537` corresponds to `~0.0115` under unconstrained `EXISTS (m,b)`; and `z_exact` uses `Uniform(m)` moments calibrated empirically by exact K4-multiset permutations (tight within `0.1%–2.1%` for `m <= 16`; at `m = 64 > 26`, finite-alphabet sparsity elevates the empirical mean `+21.1%`, so empirically `m = 8` `p ≈ 1.2×10⁻⁵` and `m = 16` `p ≈ 3.6×10⁻⁵` are far rarer than `m = 64` `p ≈ 1.37×10⁻³`).

---

## Waves 1–6 Eliminations & Exact Arbitrary-`26!` Proofs (v2 Addendum)

Following the 2-adic tower discovery, we executed a 6-wave, M10-controlled C++20 cryptanalytic assault ([`ELIMINATIONS_V2.md`](ELIMINATIONS_V2.md)) spanning **>15 billion configurations** plus exact algebraic proofs over all `26!` (`4 × 10²⁶`) possible cipher alphabets. **Zero genuine 97-character English decryptions were recovered** (`UNK-001` remains open):

| Wave | Scope Permanently Crossed Off | Result |
| :--- | :--- | :--- |
| **Wave 1A** | **Indicator-invariant (`ALL d = 0..25`) CTAK (`L = 1..24`, `<=2` err) & PTAK (`L = 1..8`)**: `130,403` KWs × 19 `{KW, AZ, KA}` triples × 4 modes (**`8.24 billion`** configs; M10 `PASS`) | **0 hits** |
| **Wave 1B** | **Arbitrary-`26!` `f`-free stepping keys**: Sawtooth+Periodic (`261,888`), 2-Key Additive CRT, trigger-reset stepped, 31-col copper-plate linear | **0 hits** (max `IC97 = 0.0445`) |
| **Wave 2** | Arbitrary-`26!` Hebern rotor; Hill / Affine-Hill / Stepped-Hill (`2×2..4×4`); Non-comm `KA + AZ` mask (M10 `PASS`); **all `409,113` Columnar (`W = 2..9`)** × Vig/Beau (`P = 1..14`, both orders) | **0 hits** |
| **Wave 3A–3B** | `5,372` K3 rotations, `6,844` rail/snake/block, `45,407` `W = 10..24` KW columnar; Bifid/Trifid (`130,405` squares); K1–K3 running keys; **Arbitrary-`26!` Gromark / 2-tap LFSRs** (`B = 8, 10, 16, 26`, M10 `PASS`); Mod-`M` folding; direct `r16` bigram PMI control (`z = -0.0945, p = 0.5605`) | **0 hits** |
| **Wave 4A–4B** | `101,184` Triangle/Ping-Pong waves (`26!`); Reverse Non-Comm (`AZ → KA`); `130,403`-KW Quagmire + `AZ` masks; Porta (`16/24` impossible); Playfair (`130,403` KWs); 98-char (`? + K4`) grids; **`58.1M` book running-key checks** (Poe, U.S. Constitution, KJV Bible, Sherlock; *Howard Carter IA URLs returned 401/503 — logged open*) | **0 hits** |
| **Wave 5–6 & Exact Proofs** | **Exact arbitrary-`26!` Quagmire I (`Ac = AZ`, `P = 2..25`)**: algebraically impossible for `{2..12, 14, 15, 17, 18, 20, 21, 22, 25}` and exhaustively eliminated by IC for `P = 13` (`0.0374`) & `P = 16` (`0.0498`); **Exact arbitrary-`26!` Quagmire II `P = 13`** (`0/676`); Periodic Affine (`P = 1..14`); `51,604` Transp × `d=0..25` CTAK; Vig/Beau + linear slope; Two/Four-Square (`130,403` KWs); Chaocipher (`900`); Reflector Enigma (`K@73 → K` impossible); heuristic Q3/Q4 SA probes (non-exhaustive) | **0 hits** |

---

## Waves 7–23 Eliminations, MITM 2-System Sweeps, 12.01M Running-Key Corpus, Sculpture Masks & Priority Candidates #1–#6 (v3 Addendum)

Extending Waves 1–6, we executed **17 additional M10-controlled C++20 waves** ([`ELIMINATIONS_V3.md`](ELIMINATIONS_V3.md)) closing the Wave 4B Howard Carter corpus gap, scanning **`12.01M` running-key letters**, and eliminating **`>10³⁸` effective keys** across non-commutative 2-system/3-stage compounds, unrestricted `W=7` double columnar & VIC disrupted transpositions, exhaustive non-crib null subsets, alternating-parity/2-adic streams, typo-tolerant 2-layer systems, mechanical/dynamic machines, sculpture-panel grids, and exact semi-arbitrary `26!` Quagmire IV (`UNK-001` remains open):

| Wave | Scope Permanently Crossed Off | Result |
| :--- | :--- | :--- |
| **Wave 7** | **Arbitrary Null-Insertion Masking (`d2 = 0..29` inter-crib nulls)** (`AZ`/`KA` `P<=15` + exact `26!` Q1/Q2 `P<=12` + `W`/`OBKR`-deleted); **26-Trigger Interrupted Keys** (3 styles × `S=0..25`); **Progressive Keys** (`2.82M` AZ/KA + exact `26!`) & **Phillips 8-Square** (`1.04M`, plus `26/26` letter exclusion) | **0 hits** (`4/4` M10 PASS) |
| **Wave 8** | **MITM Non-Commutative Double Poly (`130,414` KWs × arbitrary `P=2..14`, `KA ↔ AZ` = `61.0M` layer checks / `>10²⁴` keys)**; **MITM `Poly × Hill 2×2` (`3.13M`) & `Poly × CTAK` (`73.0M`, `ALL d=0..25`)**; **Myszkowski (`83,770`)**, **AMSCO (`184,928`)**, **2D Grid Routes (`396`)**, & **Double Columnar (`760,384`)** × Poly | **0 hits** (`4/4` M10 PASS) |
| **Wave 9** | **Periodic/Multi-Tap/LCG/XOR Gromark (`31.0M+` configs)**; **Slidefair** & **Seriated Playfair** (algebraically impossible); **Conjugated Matrix Bifid (`920k`)**; **Wheatstone Cipher Disc (`~918 BILLION` 27×26 wheel pairs via 22-step invariant)**; **M-94 / Jefferson Cylinder** (fixed-point impossible); *Hagelin M-209 SA heuristic probe (non-exhaustive)* | **0 exact hits** (`5/5` exact M10 PASS) |
| **Wave 10A–10B** | **Howard Carter *Tomb of Tut-Ankh-Amen* Vols. 1–3 + Oxford Griffith Diaries Seasons 1–9** + Egypt/Kryptos corpus (**`2,675,809` letters**, **`1.112B` OCR-tolerant checks** — closes Wave 4B gap!); **CBC/CFB Chained (`AZ`/`KA` + exact `26!`)**, **1st/2nd-Order Integrated Wheel-Stepping**, **2-Tap/Mixed/Recursive Autokey (`582k`)**, & Conditional Stepping | **0 hits** (best `10/24`; `4/4` M10 PASS) |
| **Wave 11–12** | `12,156` Transpositions × Exact `26!` Q1/Q2 + `d=0..25` PTAK + 40 Domain Q3; **27-Slot Trifid (`1.86M`)**; **MITM `Poly × Affine-Hill 2×2` (`3.13M`)**; Berlin Speeches; **Non-Reflecting 2-Rotor (`676k`) & 3-Rotor (`4.22M`)** (fixed points allowed!); Transp × Progressive/CBC (`4.14M`); Math/Coord/Date Streams (`26!`); `glthr` W-Split Groups | **0 hits** (`4/4` M10 PASS) |
| **Wave 13** | **Exact Semi-Arbitrary `26!` Quagmire IV (`130,407 × 26!`, `> 5.2 × 10³¹` keys each direction, `P = 2..14`)**; **`390` Physical `4×31` Kryptos Copper-Panel + `10×10` Fleissner Turning Grille** perms; **Byrne Chaocipher (`272,896`)**, **Authentic Portax**, **`2×13` 26-Letter Bifid (`35.2M`)**, **Double Autokey (`7.01M`)**, & **3-Stage MITM `Poly → Columnar → Poly` (`15.4M` checks / `>10²²` keys)** | **0 hits** (`6/6` M10 PASS) |
| **Waves 14–16** | **Non-Standard Physical & Sculpture Masks:** **`Mengenlehreuhr` (all `2,880` states, `154k`)** & **`Weltzeituhr` (Alexanderplatz 24-facet World Clock, `72.5k`)**; **`28×31` Copper-Plate Coordinate Planes (`2,700` exact `26!`)**; **Compass/Lodestone/Langley/Berlin/Egypt Bearings**; **K0 Morse Dot/Dash Masks (`12.9k` exact `26!`)**; **Linear-Stateful `a*C_{i-1}+b*i+c` (`675 × 26!`)**; **ALL `9,312` Prime-97 Affine Decimations**; **2-Adic Slope `(C_i - b*i)` × `888` Perms + K1–K3 `26!` Cross-Panel (`139.9k`)**; **Expanded Egypt/Berlin/Espionage Running-Key Corpus (`5.23M` letters / `2.18B` checks)** | **0 genuine hits** (`5/5` M10 PASS; 1 random `12/24` Maspero v3 outlier, `qg=-7.840`) |
| **Waves 17–18** | **Creator-Anchored Sanborn & Scheidt Systems ([`CREATOR_HYPOTHESES.md`](CREATOR_HYPOTHESES.md)):** Flipped/mirrored/extra-`L` carved copper tableau (`8` `D4` orientations + compass walks); Exact `26!` `S(P) ± K_{i%P} + d*i (+ e*i^2)` (`26,728`); Exact `GF(2)×GF(13)` two-key additive poly (incl. `(3,7)=21` `YAR×KRYPTOS`, `5.09M` families / `>10³¹` keys); **`24,217` single+double+triple K3-style matrix rotations** (ragged + padded `98..105` + `IMG_1531` 98-char `?→A..Z`, `2.31M`); K2-style phase-slip `Δ∈[-4..+4]` & `<=2` typo rescue (`3.0M`); Junction-buoy even/odd bifurcation & `2,036` binary-mask alternating tableaux (`146k`); `3,156` paper folds, accordions & *Cyrillic Projector* cylindrical helices; CRT `Z_2×Z_13` (`61.0M`); **`9.12M × 26!` general multi-tap Gromark (`B∈{5,7,8,10,12,13,16,26}`)**; Sanborn archive `26!` running keys (`20k`) | **0 hits** (`10/10` M10 PASS) |
| **Waves 19–23** | **Priority-Order Execution of Candidates #1–#6 ([`CREATOR_HYPOTHESES.md`](CREATOR_HYPOTHESES.md)):** **W19** **`34.19M`** unrestricted `W=7` double columnar + `38.8k` domain `W=5..20` + `11,990` VIC disrupted + **`705.6k`** authentic Double-VIC (all 3 orders); **W20** ALL **`4,095`** non-crib shading-letter null subsets (`{A,B,C,D,E,H,I,J,O,U,W,X}`), `1,332` periodic Cardan grilles (`M<=31`), & **`264M × 26!`** Gromark + `660` inter-crib nulls; **W21** `23` open 1986–89 Berlin/CIA/`KUBARK`/Webster/*Shadow*/Egypt texts (**`4.10M` letters**, **`1.70B`** std checks + **`131.1M × 26!`** exact Q1/Q2 running keys); **W22** Autokey+drift, **`>10³⁸`** exact `26!` integrated wheels, **`5.2M × 26!`** odd-step Gromark, **`3.2M × 26!`** 2-adic low-bit perturbation, `634k × 26!` checkerboard walks, & `88k × 26!` cubics; **W23** Typo-tolerant (`<=2` errors, `>=22/24`) `46.5k` perms (Col `W=2..8` + K3 matrices, all 3 orders), `4.69M` 130k keyed Q2, & **`7.66M`** 98→97 omit-1 `Sub→Transp` | **0 hits** (`15/15` M10 PASS) |

---

## One-Command Byte-for-Byte Reproduction

Requires `g++` (C++20 with OpenMP), `python3`, `gzip`, `sha256sum`, and `diff` (zero third-party libraries for verification):

```bash
# v1 Core 2-Adic Tower & M10 Verification (~90s full incl. 1M shuffles; ~15s with --fast):
./scripts/reproduce_all.sh
./scripts/reproduce_all.sh --fast

# v2 Waves 1-6 Eliminations & Exact 26! Proofs (~5s --fast; ~90s full across all 11 standalone binaries):
./scripts/reproduce_eliminations_v2.sh --fast
./scripts/reproduce_eliminations_v2.sh

# v3 Waves 7-23 Eliminations, MITM, Machines, Sculpture Masks & Priority Candidates #1-#6 (~25s --fast; ~100-120s full):
./scripts/reproduce_eliminations_v3.sh --fast
./scripts/reproduce_eliminations_v3.sh
```

All temporary binaries and decompressed wordlists/quadgram tables are staged in an ephemeral `mktemp -d` directory and removed automatically on exit, leaving zero untracked artifacts in the working tree.

To regenerate the visual exhibit PNG (requires `matplotlib`, `numpy`, and `pillow`; strictly zero `scipy`):

```bash
uv run --offline --with matplotlib --with numpy --with pillow python3 src/generate_k4_exhibit.py
```

---

## Repository Contents

- [`DOSSIER.md`](DOSSIER.md) — Authoritative M16-audited forensic dossier & full 10-mystery triage table
- [`CREATOR_HYPOTHESES.md`](CREATOR_HYPOTHESES.md) — Primary-source study of Jim Sanborn & Ed Scheidt's archival papers, companion artworks (*Cyrillic Projector*, *Antipodes*, *Secret Past*, *Copper Veil*), and the priority-order execution & audit of Candidates #1–#6 (Waves 19–23)
- [`ELIMINATIONS_V2.md`](ELIMINATIONS_V2.md) — Complete v2 Waves 1–6 elimination matrix, exact `26!` proofs & surviving open space
- [`ELIMINATIONS_V3.md`](ELIMINATIONS_V3.md) — Complete v3 Waves 7–23 elimination matrix, MITM/machine/12.01M RK corpus/sculpture/creator/priority sweeps & exact semi-arbitrary `26!` proofs
- [`PRIOR_ART.md`](PRIOR_ART.md) — Timestamped prior-art audit (29 Dec 2026) crediting Bean (2021), Patrick (2026), and material gaps
- [`scripts/reproduce_all.sh`](scripts/reproduce_all.sh) — One-command byte-for-byte v1 verification harness (`--fast` and full 1M-shuffle modes)
- [`scripts/reproduce_eliminations_v2.sh`](scripts/reproduce_eliminations_v2.sh) — One-command byte-for-byte v2 Waves 1–6 verification harness
- [`scripts/reproduce_eliminations_v3.sh`](scripts/reproduce_eliminations_v3.sh) — One-command v3 Waves 7–23 verification harness
- [`src/`](src/) — v1 certification sources (`k4_2adic_certify_v2.cpp`, `k4_controls_and_segments.py`, `k4_open_p22_and_m10.cpp`, `voynich_singulion_check.py`, `generate_k4_exhibit.py`)
- [`src/eliminations_v2/`](src/eliminations_v2/) — 12 portable zero-warning C++20 Wave 1–6 elimination & exact arbitrary-`26!` proof engines
- [`src/eliminations_v3/`](src/eliminations_v3/) — 17 portable zero-warning C++20/OpenMP Wave 7–23 elimination, MITM, machine, sculpture-geometry, creator-anchored & priority-candidate engines
- [`evidence/`](evidence/) — Canonical `k4_ciphertext.txt` (`EVID-001`), `kw_alphabets.txt.gz` (`130,403` keywords, `EVID-008`), and `quadgrams.bin.gz` (3.94M-letter English quadgram scorer)
- [`reports/`](reports/) — Byte-identical verified v1 logs, [`reports/eliminations_v2/`](reports/eliminations_v2/) Wave 1–6 logs, and [`reports/eliminations_v3/`](reports/eliminations_v3/) Wave 7–23 logs
- [`exhibits/kryptos_k4_2adic_exhibit.png`](exhibits/kryptos_k4_2adic_exhibit.png) — High-resolution 2-panel exhibit (`3000×1650`, 150 DPI)
- [`audits/`](audits/) — `uncover` v4.0.0 Blood receipts (`ach_case.json`, `publication_manifest.json`, `evidence_ledger.ndjson`, `EVID-009..012`, `evidence_verify.json`, `report_check.json`) and [`M16_PEER_REVIEW.md`](audits/M16_PEER_REVIEW.md)
- [`LICENSE`](LICENSE) — MIT License
