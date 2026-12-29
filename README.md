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

## One-Command Byte-for-Byte Reproduction

Requires `g++` (C++20), `python3`, `gzip`, `sha256sum`, and `diff` (zero third-party libraries for verification):

```bash
# Full byte-for-byte reproduction (~90s including all 1,000,000 shuffles):
./scripts/reproduce_all.sh

# Fast deterministic check (~15s: SHA-256 checks + C++20 build + Python controls + M10 classical sweeps):
./scripts/reproduce_all.sh --fast
```

All temporary binaries and decompressed wordlists are staged in an ephemeral `mktemp -d` directory and removed automatically on exit, leaving zero untracked artifacts in the working tree.

To regenerate the visual exhibit PNG (requires `matplotlib`, `numpy`, and `pillow`; strictly zero `scipy`):

```bash
uv run --offline --with matplotlib --with numpy --with pillow python3 src/generate_k4_exhibit.py
```

---

## Repository Contents

- [`DOSSIER.md`](DOSSIER.md) — Authoritative M16-audited forensic dossier & full 10-mystery triage table
- [`PRIOR_ART.md`](PRIOR_ART.md) — Timestamped prior-art audit (29 Dec 2026) crediting Bean (2021), Patrick (2026), and material gaps
- [`scripts/reproduce_all.sh`](scripts/reproduce_all.sh) — One-command byte-for-byte verification harness (`--fast` and full 1M-shuffle modes)
- [`src/k4_2adic_certify_v2.cpp`](src/k4_2adic_certify_v2.cpp) — Zero-warning C++20 1M-shuffle certifier (`EVID-002`, byte-identical)
- [`src/k4_controls_and_segments.py`](src/k4_controls_and_segments.py) — Zero-dependency Python exact rational controls, segments & `SYNTH A–E` (`EVID-004`, byte-identical)
- [`src/k4_open_p22_and_m10.cpp`](src/k4_open_p22_and_m10.cpp) — Zero-warning C++20 M10 positive controls & Quagmire/CTAK/PTAK sweeps (`EVID-006`, byte-identical)
- [`src/voynich_singulion_check.py`](src/voynich_singulion_check.py) — Reproducible Voynich `ZL3b` singulion audit (stdlib + NumPy only; pass external `ZL.txt` path as `argv[1]`)
- [`src/generate_k4_exhibit.py`](src/generate_k4_exhibit.py) — Reproducible 2-panel dark-slate Matplotlib exhibit generator
- [`evidence/k4_ciphertext.txt`](evidence/k4_ciphertext.txt) — Canonical 97-character K4 ciphertext (`EVID-001`, byte-identical)
- [`evidence/kw_alphabets.txt.gz`](evidence/kw_alphabets.txt.gz) — Gzipped `130,403` unique 26-letter keyword alphabets (`EVID-008`, decompressed SHA-256 verified)
- [`reports/`](reports/) — Byte-identical verified stdout logs (`certify_v2_1M_output.txt`, `controls_and_segments_output.txt`, `open_p22_and_m10_output.txt`, `voynich_singulion_output.txt`)
- [`exhibits/kryptos_k4_2adic_exhibit.png`](exhibits/kryptos_k4_2adic_exhibit.png) — High-resolution 2-panel exhibit (`3000×1650`, 150 DPI)
- [`audits/`](audits/) — `uncover` v4.0.0 Blood receipts (`ach_case.json`, `publication_manifest.json`, `evidence_ledger.ndjson`, `EVID-009..012`, `evidence_verify.json`, `report_check.json`) and [`M16_PEER_REVIEW.md`](audits/M16_PEER_REVIEW.md)
- [`LICENSE`](LICENSE) — MIT License
