# Independent M16 Read-Only Peer-Verification Audit Log (`Id: NULL`)

- **Protocol:** `adjudicate-ach-holdout` Module M16 (Strictly Read-Only Peer-Verifier under Neutral `Id: NULL` Anti-Sycophancy Masking) + Independent From-Scratch Empirical Challengers
- **Case:** `KRYPTOS_K4_2ADIC_TOWER_2026_12`
- **Audit Dates (UTC):** 29 December 2026 (Round 1 `FAIL` -> M1 Remediation -> Round 2 `PASS_WITH_CAVEATS`, `17:41:00Z`)
- **Final M16 Round 2 Verdict:** **`PASS_WITH_CAVEATS`** (**Gate Verdict:** **`APPROVE`**; **Forensic Integrity:** **`CLEAN`**)

---

## 1. Round 1 Audit (`FAIL`) → Itemized Defect Closure in Round 2 (`6/6 CLOSED`)

Round 1 independent read-only peer verification confirmed that the core mathematical 2-adic tower and blind 73-character holdout observation is mathematically real, while issuing **`FAIL`** due to **6 concrete technical, statistical, classical-sweep, and custody defects (D1–D6)**. Every single defect was remediated in Milestone M1 and independently re-verified directly against freshly compiled/executed disk sources in Round 2:

| Defect | Round 1 (`FAIL`) Finding | Round 2 Direct Disk Verification Evidence | Status |
| :---: | :--- | :--- | :---: |
| **D1** | Naive binomial moments (`11/m` ignoring 2 triples `E, T`), unaligned tower/KA look-elsewhere, undisclosed `(m=32, b=23)` lift | Verified `exact_indep_moments` (`src/k4_2adic_certify_v2.cpp:55-64`) against exact rational brute-force enumeration over `m^2`/`m^3` tuples (`m=2,3,4,5,8,16`, max diff `< 1e-14`, confirming `E = 13/m - 2/m^2`). Freshly compiled full 1M-shuffle run reproduced `reports/certify_v2_1M_output.txt` byte-for-byte (`0` diff lines): `sum_z_exact16 = 19.335119`, `sum_hits_16 = 34/44`, AZ `6/1M (p_PS=7.0e-6)`, AZ+KA `11/1M (p_PS=1.2e-5)`, AZ+KA + blind`(r8 OR r16)` `0/1M (p_PS=1.0e-6)`, `(m=32, b=23)` disclosed at `4/11 (z_exact=5.801383)`. | **CLOSED** |
| **D2** | Index-sensitive fine-bit cosine & unaligned `m=2..80` look-elsewhere | Verified 4-way assertion (`0/1-based × A=0/1`, `delta < 1e-12`) AND independently proved `fine16_cos = 0.4478213567` has `0.000e+00` drift across all 16 cyclic residue shifts `s=0..15` (`<= 1.67e-16` across all 256 shifts). Verified exact `2^8` dot sign-flip `p=0.027344` (`7/256`) and unconditioned 1M frozen-crib shuffle `114,150/1,000,000` (`p_PS=0.114151`) disclosed transparently. Verified aligned scale-invariant `t`-stat `m=2..80` (`N=100k`) byte-for-byte (`4/100k`, `151/100k`, `536/100k`). | **CLOSED** |
| **D3** | Post-hoc `prim6` bucket selection; missing `K1–K3`/`SYNTH A–E` controls, Bean sum `47`, and `b=0`/`m=2` identity notes | Zero occurrences of `prim6`. Independently re-derived `coll5 = {2,3,6,8,15}` and `all8 = {2,3,5,6,8,9,12,15}` (0 ties across raw counts, distinct letters, and English weights). Verified `coll5` (`30 vs 18, p=0.05570`), `all8` (`42 vs 31, p=0.12082`), all 3 disjoint segments positive at `m=4,8,16`, exact rational `exact_moments_for_mults` across `K1–K4` & `SYNTH A–E`, clean `SYNTH E` seed (`Random(20261229)` peaking at `m=2`), Bean cyclic sum `47`, and explicit `b=0`/`m=2` identity disclosures. | **CLOSED** |
| **D4** | Omitted `P=22`, `P=14,15` dead code, unlogged exploratory sweeps, overbroad Quagmire IV wording | Verified `src/k4_open_p22_and_m10.cpp` compiles with 0 warnings, enforces portable `argv[1]` + non-zero exit (`1`) on missing/empty file, passes all 4 outer-loop (`130,403` KW) E2E M10 controls (`Quagmire P=22`, `CTAK L=7 Vig`, `PTAK L=7 Vig`, `CTAK/PTAK L=7 VBf`), proves 13 periods (`2..7,9,10,14,15,17,21,25`) algebraically impossible, logs `0` hits across all 11 open Quagmire periods (incl. `P=22`), `P=26` (`39,904` crib-consistent, `0` with covered `IC>=0.060`, max `0.05714`), CTAK (`244,505,625` configs, `0` exact / `0` within 2 misses), and PTAK (`88,022,025` configs, `0` exact / `0` within 1 miss / `588` at `L=9` within 2 misses). `kw_alphabets.txt` verified `130,403/130,403` unique valid A–Z permutations. All unbacked legacy sweep claims dropped. | **CLOSED** |
| **D5** | Failed ledger runs (`EVID-009/010`), stale `inputs_sha256`, empty `unknowns.json` | Clean `uncover init`, populated `sources.json`/`claims.json`/`unknowns.json` (`UNK-001..003`), `uncover evidence verify` -> `PASS_CUSTODY_INTACT` (`12/12` `exit_code == 0`, `0` mismatches, 100% live `inputs_sha256` & `output_sha256` parity, `prov_log_written: false`). | **CLOSED** |
| **D6** | ACH single-root inflation (`5` roots) & `E7` mod-2 double-counting | Verified `ach_case.json == publication_manifest.json["ach_case"]`: `raw_evidence_count = 6`, `E1..E5` collapsed under `CIA_KRYPTOS_SCULPTURE_1990`, `E6` under `SMITHSONIAN_RR_AUCTION_2025_2026`, `E7` removed (`unique_root_sources == independent_root_count == 2`). Bean (2021) and Patrick (2026) credited in Prior Art & source lineage (`counted_as_independent_corroboration: false`). | **CLOSED** |

---

## 2. Read-Only `uncover` v4.0.0 Blood Gate Audit (`5/5 PASS`)

| # | Gate Command (Read-Only, NO `--case`) | Exit | Verdict & Receipt |
| :---: | :--- | :---: | :--- |
| 1 | `uncover evidence verify` | `0` | **`PASS_CUSTODY_INTACT`** (`12/12` records, `0` mismatches) — [`evidence_verify.json`](evidence_verify.json) |
| 2 | `uncover report-check` | `0` | **`PASS_REPORT_PREFLIGHT`** (`EVID-001..009`, `0` blocking issues, `0` warnings) — [`report_check.json`](report_check.json) |
| 3 | `uncover adjudicate ach` | `0` | **`PASS`** (`valid: true`, `unique_root_sources: 2`, leading `H1` `0.0000` inconsistency) — [`EVID-010_adjudicate_ach.json`](EVID-010_adjudicate_ach.json) |
| 4 | `uncover integrity full-audit` | `0` | **`PASS`** (`independent_root_count: 2`, `NOVELTY_UNVERIFIED`, `violation_count: 0`) — [`EVID-011_integrity_full-audit.json`](EVID-011_integrity_full-audit.json) |
| 5 | `uncover adjudicate publication-gate` | `0` | **`ELIGIBLE_WITH_MANDATORY_CAVEATS`** (`eligible: true`, `0` prohibited phrases, `0` violations) — [`EVID-012_adjudicate_publication-gate.json`](EVID-012_adjudicate_publication-gate.json) |

---

## 3. Full-Suite Build, Diff & Independent Challenger Verification

| Verification Target | Method | Result |
| :--- | :--- | :--- |
| `src/k4_2adic_certify_v2.cpp` | Fresh `g++ -std=c++20 -O3 -Wall -Wextra` build in isolated temp dir -> full 1M + 100k run -> `diff -u reports/certify_v2_1M_output.txt` | **PASS** (`0` warnings, `0` diff lines) |
| `src/k4_controls_and_segments.py` | `python3 -B` execution -> `diff -u reports/controls_and_segments_output.txt` | **PASS** (`0` diff lines) |
| `src/k4_open_p22_and_m10.cpp` | Fresh `g++ -std=c++20 -O3 -Wall -Wextra` build + CLI error guards (`missing`, `empty`, `short-lines`, missing default CWD -> all `exit 1`) -> `diff -u reports/open_p22_and_m10_output.txt` | **PASS** (`0` warnings, `0` diff lines) |
| `src/voynich_singulion_check.py` | `python3 -B` execution on canonical `ZL.txt` -> `diff -u reports/voynich_singulion_output.txt` | **PASS** (`0` diff lines; stdlib + NumPy only) |
| **Challenger 1 (Math/MC Oracle)** | From-scratch Python `Fraction` brute-force (`0/11` mismatches) + fresh-seed C++20 `xoshiro256**` Monte Carlo (`500k` full-97 + `500k` frozen-crib + `100k` `m=2..80` + `600k` pooled `B3`) | **`APPROVE`** — all primary counts replicated within `|Z| <= 1.15`; `A5/A6/B1t/B2t/B3t` `argmax == EXISTS` identically |
| **Challenger 2 (Classical & Voynich)** | Independent periodic oracle (`P=2..26`), **640/640** planted-ciphertext stress tests (`40` Quagmire, `375` CTAK, `225` PTAK, max IC err `4.955e-13`), 64 fixed-only triples (`0` hits), independent `P=26` (`39,904`) & PTAK `L=9` (`588` at `4/6`) oracles, plus full-corpus `N=227` Voynich audit + 3 IVTFF parsers | **`APPROVE`** — `640/640 PASS`, `14/14` Voynich blocks matched to `0.0000`, `0` qualitative changes at `N=227` |

---

## 4. Non-Blocking Caveats Surfaced & Addressed in Release Deliverables

Zero Critical or Major defects remained in Round 2. All Minor non-blocking caveats identified by M16 Round 2 and the two Challengers were carried forward transparently into [`DOSSIER.md`](../DOSSIER.md), [`README.md`](../README.md), and the visual exhibit:

1. **Executive Summary Caveat Placement (M16 Finding 1):** All key narrowed statistical caveats (`fine16_cos` unconditioned 1M `p_PS = 0.114151`, `(m=32, b=23)` tie, unbiased `coll5`/`all8`, small-amplitude blind excess across all three disjoint unseen segments) are surfaced directly in the Executive Summary of `DOSSIER.md` and `README.md`.
2. **Secondary `B5t` `argmax` vs `EXISTS (m,b)` & `m > 26` Moment Calibration (M16 Finding 2 / Challenger 1):** `k4_2adic_certify_v2.cpp` evaluates `B5t` (`m=2..80, ANY hi`) on the single crib `argmax-z` (`536/100k`, `p_PS = 0.005370`), whereas on K4 `(64, 7)` beats `(16, 7)` in `z_exact` (`6.294 > 6.099`) due to `+21.1%` finite-alphabet mean shift at `m = 64 > 26`; Challenger 1 verified that the apples-to-apples unconstrained `EXISTS (m,b)` rate on `ANY hi` is **`1,147/100,000` (`p_PS = 0.01148`)**, and empirically `m = 8` (`p ≈ 1.2e-5`) and `m = 16` (`p ≈ 3.6e-5`) are 38×–114× rarer than `m = 64` (`p ≈ 1.37e-3`). Disclosed verbatim in `DOSSIER.md` and `README.md`.
3. **Canonical Manifest Precedence (M16 Finding 3):** [`publication_manifest.json`](publication_manifest.json) is exported as the canonical v3.0 claim/lineage registry (noting auxiliary CLI-default field drift in local M1 `sources.json`/`claims.json` with zero effect on custody or Blood gates).
4. **Harmless `K3_PT` Typo Past Index 97 (M16 Finding 4):** `src/k4_controls_and_segments.py:21` omits `HAND` (~idx 138) and types `FLECKER` (~idx 260) in `K3_PT`, with zero computational impact because `eval_ctrl` slices strictly `[:97]` (verified 100% exact on `K1`, `K2[:97]`, `K3[:97]`). Kept byte-identical to `EVID-004` to preserve locked SHA-256 custody.
5. **Voynich `<fRos>`, Scribe 5 & Small-Sample Precision (M16 Finding 5 / Challenger 2 V1–V2):** `src/voynich_singulion_check.py` evaluates the `226` numbered folios (omitting Rosettes foldout `<fRos>`, `N = 227` verified identical qualitatively with max cosine delta `<= 0.0036`); the `16` Herbal Q1–7 cross-scribe/Currier A↔B spreads comprise `14` Scribe 1↔2 plus `2` Scribe 1↔Scribe 5 (`$H=5`, Q6 `f41v|f42r`, `f47v|f48r`); and homogeneous Q13 (`n=4`) and Q20 (`n=5`, `n=4`, `$H=@` on `f115r`) small-sample caveats are preserved verbatim in `DOSSIER.md`.
