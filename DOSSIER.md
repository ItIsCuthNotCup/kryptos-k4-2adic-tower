# Forensic Cryptanalytic Dossier: A Blind-Validated 2-Adic Modular Collision Tower in CIA Kryptos K4 & 10-Mystery Feasibility Triage

![2-Panel Visual Exhibit: Kryptos K4 2-Adic Modular Collision Tower (C_i + 7i) mod 2^k and Blind 73-Character Non-Crib Holdout](exhibits/kryptos_k4_2adic_exhibit.png)

> **Case ID:** `KRYPTOS_K4_2ADIC_TOWER_2026_12`  
> **Audit Date:** 29 December 2026  
> **Custody & Publication Gate (`uncover` v4.0.0 Blood):** `PASS_CUSTODY_INTACT` (`12/12`, `0` mismatches) · `ELIGIBLE_WITH_MANDATORY_CAVEATS` (`0` violations) · `2` Independent Roots  
> **Independent M16 Peer-Verification Verdict (Round 2, `Id: NULL`):** **`PASS_WITH_CAVEATS`** (`6/6` Round 1 defects closed; `APPROVE`)  
> **Originality Ceiling:** **`NOVELTY_UNVERIFIED`** (`numerical_originality_probability: null`)  
> **Decipherment Status:** **K4 Plaintext & Encryption Method Remain UNSOLVED (`UNK-001`)**

---

## Executive Summary

On 3 November 1990, sculptor Jim Sanborn unveiled *Kryptos* at CIA Headquarters in Langley, Virginia. Three of its four carved cipher panels (`K1`–`K3`) were solved in the 1990s; the final 97-character passage (**K4**) remains publicly unbroken as of **29 December 2026**, even though journalists Jarett Kobek and Richard Byrne located Sanborn's plaintext scraps in Smithsonian archives in September 2025 (keeping the text secret) and Paradigm acquired Sanborn's auctioned archive via RR Auction for `$962,500` in November 2025 (disclosed June 2026).

After systematically triaging all **10 requested unsolved mysteries** under strict mathematical feasibility (`uncover gate`) and ethical (**Zero Vigilante Naming**) firewalls (Section 6), **Kryptos K4** emerged as the primary computational target (`N = 97 > U = 11.57`, unicity margin `8.38×`, `PROCEED_TO_CALIBRATED_SOLVER`), supplemented by a reproducible codicological audit of the **Voynich Manuscript** (`ZL3b`) and a flatness check of **Cicada 3301 Liber Primus LP2**.

### Plain-English Summary of What Was Found & Certified

1. **The 2-Adic Modular Collision Tower (`CLM-01`):** Extending **Richard Bean's** (*HistoCrypt* 2021) crib-distance diagnostic (cyclic mod-26 sum `47`) and **Colin Patrick's** (`kryptosbot.com/crib-parity/`, Oct/Dec 2026) Lean-verified base mod-2 crib-parity alignment `(C_i + i) mod 2`, we tested all `3,239` linear congruences `(C_i + b·i) mod m` (`m = 2..80`, `b = 0..m-1`) on K4's 24 officially confirmed crib letters (`EASTNORTHEAST` at 0-based `21..33`, `BERLINCLOCK` at `63..73` — 13 distinct letters, **11 independent degrees of freedom**: 7 letter pairs plus 2 triples `E`, `T`). In standard `A=0..Z=25` arithmetic, the top 6 models (`hi >= 4`) are exclusively the **2-adic tower `(C_i + 7i) mod 2^k` (`k = 1..6`)**: repeated plaintext letters collide on the exact same residue at `11/11` (`m=2`), `9/11` (`m=4`), `8/11` (`m=8`), `6/11` (`m=16`, `#1` overall, exact 7-pair+2-triple `z_exact = 6.099249`), `4/11` (`m=32`, tied with alternate lift `b=23`), and `3/11` (`m=64`). Across the pre-specified 4-level tower (`m ∈ {2, 4, 8, 16}`), K4 scores `sum_hits_16 = 34/44` and `sum_z_exact16 = 19.335119` (`1,000,000`-shuffle Phipson-Smyth bounds: `6/1,000,000`, `p_PS = 7.0×10⁻⁶` over `AZ`; `11/1,000,000`, `p_PS = 1.2×10⁻⁵` over `AZ+KA`). Critically, `m=13` and `m=26` at `b=7` score **`0/11`**, and the `KRYPTOS` keyed alphabet (`KA`) collapses straight to random expectation (`6, 3, 2, 1`).
2. **Blind Out-of-Sample Validation on the 73 Unseen Characters (`CLM-02`):** Using **zero crib leakage**—mapping standard English letter frequencies purely through the 24 crib residues and subtracting exact marginal-convolution baselines on the 73 unseen positions (`0..20`, `34..62`, `74..96`)—`(C_i + 7i) mod 2^k` predicts the residue excess of K4's unseen ciphertext across `m = 4, 8, 16` (`r4 = +0.943229`, `r8 = +0.790674`, `r16 = +0.558557`; frozen-crib 1M-shuffle `p_PS = 0.012556` at `m=8`, `p_PS = 0.017314` at `m=16`, `r8 AND r16 p_PS = 0.002219`), with positive correlations independently in **all three disjoint unseen segments** (`[0..20]`, `[34..62]`, `[74..96]`) and strict 4-way indexing invariance (`delta < 10⁻¹²`). Joint `1,000,000`-shuffle certification requiring both the `AZ+KA` pre-specified tower (`sum_z_exact >= 19.335`) AND blind holdout (`r8 OR r16`) occurred **`0 / 1,000,000` times (`p_PS = 1.0×10⁻⁶`)**.
3. **Structural Constraint & M10-Verified Classical Eliminations (`CLM-03`, `CLM-04`):** Synthetic positive controls (`SYNTH A–E`) show why a standard large-slope mod-26 linear key (`SYNTH A`) peaks at `m = 13` (`11/11`) rather than `m = 16`, whereas a **small-amplitude** bounded positional shift (`SYNTH B`) or 4-bit-preserving step (`SYNTH C–D`) suppresses mod-26 wraparound and reproduces both the `(m=16, b=7)` tower and blind 73-character signal. Separately, consolidated C++20 sweeps over `130,403` keyword alphabets (`4/4` full-outer-loop E2E M10 positive controls `PASS`) eliminate all `13` algebraically impossible periods (`P ∈ {2..7, 9, 10, 14, 15, 17, 21, 25}` for any 26-letter alphabet), all `11` open Quagmire periods `P ∈ {8, 11, 12, 13, 16, 18, 19, 20, 22, 23, 24}` (`0` hits, `d=0`, `>=1` fixed alphabet in `{AZ, KA}` or `KW/KW`), all `39,904` `P=26` configs above covered `IC >= 0.060` (max `0.05714`), `244,505,625` 2-alphabet CTAK configs (`L = 1..25`, `0` exact / `0` within 2 misses), and `88,022,025` 2-alphabet PTAK configs (`L = 1..9`, `0` exact / `0` within 1 miss).

> [!IMPORTANT]
> **Mandatory Epistemic Scope, Narrowed Statistical Caveats & Open Unknowns (Post-M16 Round 2 Audit)**
> - **Explicit Unsolved Disclaimer (`UNK-001`):** This study **does NOT decrypt K4**. **K4's exact encryption algorithm and remaining 73 plaintext characters remain unsolved (`UNK-001`)**. The 2-adic modular tower is an observed statistical constraint on K4's ciphertext, not a recovered decryption key.
> - **Originality Strictly Capped at `NOVELTY_UNVERIFIED` (`UNK-002`, `UNK-003`):** Live open-web searches as of 29 December 2026 found zero public reports of the `(C_i + 7i) mod 2^k` (`k = 2..6`) tower or 73-character blind holdout beyond Patrick's base mod-2 layer. However, because closed Kryptos mailing-list archives (Yahoo Groups/Groups.io), private Discord servers, and Paradigm's private Sanborn archive remain unread (`UNK-002`), and independent external scholarly peer review has not yet occurred (`UNK-003`), originality is strictly capped at `NOVELTY_UNVERIFIED` (`numerical_originality_probability: null`).
> - **Narrowed Statistical Caveats Surfaced Up Front (M16 Round 2 & Challenger Carry-Forward):**
>   1. **Bit-3 Fine-Cosine Conditioning (`0.11415`):** While the strictly index-invariant fine bit-3 cosine `fine16_cos = +0.447821` yields an exact `2^8` dot sign-flip `p = 0.027344` (`7/256`), its **unconditioned 1,000,000 frozen-crib non-crib shuffle** probability is **`114,150 / 1,000,000` (`p_PS = 0.114151`)**, and bit 4 (`m = 32`) drops to the noise floor (`fine_cos = +0.064939`, `p = 0.363281`).
>   2. **Mod-32 Alternate Lift Tie:** At `m = 32`, `b = 7` (`4/11`, `z_exact = 5.801383`) is tied in 11-DOF hits with its alternate mod-32 lift `b = 23` (`4/11`, `z_exact = 5.801383`; 13-pair `5/13` vs `4/13`; blind `r32 = +0.4133` vs `+0.3911`).
>   3. **Zero-Frequency-Table Majority-Bucket Controls:** Unbiased, **zero-frequency-table** buckets show positive direction in all three disjoint unseen segments, with full 73-character totals `coll5 = 30 vs 18` (1-sided Binomial `p = 0.05570`; challenger exact 500k shuffle `p_PS = 0.05274`) and `all8 = 42 vs 31` (1-sided Binomial `p = 0.12082`; challenger 500k shuffle `p_PS = 0.12533`).
>   4. **Secondary `m = 2..80 (ANY hi)` Look-Elsewhere & `m > 26` Moment Calibration:** In the secondary `m = 2..80 (ANY hi)` look-elsewhere sensitivity row, `k4_2adic_certify_v2.cpp` evaluates `t_blind >= t16` on the single crib `argmax-z` (`536/100,000`, `p_PS = 0.005370`); because K4's global unconstrained `z_exact` argmax is `(m=64, b=7)` (`z_exact = 6.293676`, `t_blind = +0.521`), an independent challenger verified that the apples-to-apples unconstrained `EXISTS (m,b)` rate over all `3,239` `ANY hi` models is **`1,147/100,000` (`p_PS = 0.01148`, `~0.0115`)**. Furthermore, `z_exact` uses analytical `Uniform(m)` moments as a permutation-calibrated score: for `m <= 16` analytical and true finite-alphabet (`0..25`) permutation moments agree within `0.1%–2.1%`, whereas at `m = 64 > 26` finite-alphabet sparsity elevates the empirical mean by `+21.1%` (`0.2454` vs `0.2026`), meaning empirically `m = 8` (`p ≈ 1.2×10⁻⁵`) and `m = 16` (`p ≈ 3.6×10⁻⁵`) are far rarer than `m = 64` (`p ≈ 1.37×10⁻³`).
>   5. **Small-Amplitude Unseen Signal & Open Null Hypothesis (`H2_NULL`):** Because the blind excess amplitude is modest across all three disjoint unseen segments and K4's true mechanism is undisclosed, `H2_NULL` (rare statistical chance) remains an explicitly retained competing hypothesis until K4's algorithm is revealed.

---

## Observed, Inferred, and Unknown Boundary

| Epistemic Category | Verbatim Scope & Verified Basis |
| :--- | :--- |
| **Observed (Deterministic & Verified)** | • Canonical 97-char K4 ciphertext (`EVID-001`, SHA-256 `2797de14...`), 24 official Sanborn cribs (`EASTNORTHEAST` `21..33`, `BERLINCLOCK` `63..73`), and cipher feasibility gate `EVID-009` (`N = 97 > U = 11.57`, `PROCEED_TO_CALIBRATED_SOLVER`).<br>• Exact 7-pair + 2-triple occupancy collisions (`11, 9, 8, 6, 4, 3` out of 11 DOF for `m = 2..64`, `b = 7`; `sum_hits_16 = 34/44`, `sum_z_exact16 = 19.335119`; `m=13, 26 -> 0/11`; `KA -> 6, 3, 2, 1`; `m=32, b=23 -> 4/11`) and Bean (2021) cyclic mod-26 sum `47` (`EVID-002..005`).<br>• 4-way indexing invariance (`delta < 10⁻¹²`), blind 73-character excess correlations (`r4 = +0.943229`, `r8 = +0.790674`, `r16 = +0.558557`, `fine16_cos = +0.447821`, `fine32_cos = +0.064939`), all three disjoint unseen segments positive, `coll5` (`30 vs 18`), `all8` (`42 vs 31`), and all 1M-shuffle / 100k-shuffle Phipson-Smyth bounds (`EVID-003`, `EVID-005`).<br>• Exact periodic bijection impossibility (`13` periods), `4/4` full-loop E2E M10 positive controls (`PASS`), `0` hits across `11` open Quagmire periods (incl. `P=22`), `39,904` `P=26` configs (`0` at covered `IC >= 0.060`, max `0.05714`), `0/244,505,625` CTAK (`L=1..25`), and `0/88,022,025` PTAK (`L=1..9`) hits within declared `d=0` 2-alphabet scope (`EVID-006..008`).<br>• Independent Voynich `ZL3b` (`226` numbered folios, `8,029` types, `38,444` tokens) Herbal Q1–7 cross-scribe confounding (`16/47`; `16/46` excl. `f1`) and homogeneous Q13 (`n=4`) / Q20 (`n=5`, `n=4`) monotonic decay + `confoliate > exterior` ([`reports/voynich_singulion_output.txt`](reports/voynich_singulion_output.txt)); Cicada LP2 flat `IC = 0.03448 = 1/29`. |
| **Inferred (Bounded Interpretation)** | • Synthetic benchmarks `SYNTH A–E` indicate that if the 2-adic tower arises from K4's true encryption mechanism (`H1`), that mechanism suppresses frequent mod-26 wraparounds on low bits (e.g., via a small-amplitude bounded positional step or 4-bit-preserving operation) rather than applying a standard large-slope linear mod-26 shift (`CLM-03`).<br>• Live open-web searches on 29 December 2026 found no prior publication of the `k = 2..6` tower or 73-char holdout, bounded strictly to `NOVELTY_UNVERIFIED` (`CLM-05`).<br>• Voynich Q13/Q20 monotonic decay + `confoliate > ext` refutes the factual premises of Nick Pelling's Dec 6, 2026 "BSAAFU" hypothesis without claiming Voynich decipherment. |
| **Unknown (Explicit Open Unknowns)** | • **`UNK-001` (High):** K4's exact undisclosed encryption algorithm and remaining 73 plaintext characters remain unsolved.<br>• **`UNK-002` (High):** Closed/private Kryptos mailing lists (historical Yahoo Groups/Groups.io), private Discord servers, and Paradigm's private Sanborn archive (`$962,500`, Nov 2025) remain unread.<br>• **`UNK-003` (Medium):** Independent external scholarly peer review has not yet been conducted (`independent_external_verification = false`). |

---

## 1. Provenance & Chain of Custody (`uncover` v4.0.0 Blood)

All primary evidence, deterministic source code, execution logs, and adjudication artifacts are SHA-256 hashed under [`uncover`](https://github.com/ItIsCuthNotCup/uncover-anything) v4.0.0 (Blood) and exported verbatim in [`audits/`](audits/). Every single one of the `12` records in [`audits/evidence_ledger.ndjson`](audits/evidence_ledger.ndjson) completed with `exit_code == 0` and maintains **100% live `inputs_sha256` and `output_sha256` parity** against the byte-identical files bundled in this repository (independently verified by M16 Round 2). [`audits/publication_manifest.json`](audits/publication_manifest.json) is the canonical v3.0 claim and source-lineage registry governing all Blood gates.

### 1.1 Complete SHA-256 Evidence Custody Ledger (`EVID-001`–`EVID-012`)

| Evidence ID | Stage / Command | Primary Artifact / Role | Root Collection | Input / Output SHA-256 (Prefix) & Status |
| :--- | :--- | :--- | :--- | :--- |
| `EVID-001` | `INGEST` | [`evidence/k4_ciphertext.txt`](evidence/k4_ciphertext.txt) (`97` chars, `digitized_reproduction`) | `CIA_KRYPTOS_SCULPTURE_1990` | `2797de1451ab9711...` · `exit 0` |
| `EVID-002` | `INGEST` | [`src/k4_2adic_certify_v2.cpp`](src/k4_2adic_certify_v2.cpp) (`internal_research_output`, 0 warnings) | `CIA_KRYPTOS_SCULPTURE_1990` | `d3039c52e86e1d35...` · `exit 0` |
| `EVID-003` | `INGEST` | [`reports/certify_v2_1M_output.txt`](reports/certify_v2_1M_output.txt) (1M-shuffle deterministic log) | `CIA_KRYPTOS_SCULPTURE_1990` | `203494bfe596f29c...` · `exit 0` |
| `EVID-004` | `INGEST` | [`src/k4_controls_and_segments.py`](src/k4_controls_and_segments.py) (exact `Fraction` controls & segments) | `CIA_KRYPTOS_SCULPTURE_1990` | `e78d3e6db7cd782d...` · `exit 0` |
| `EVID-005` | `INGEST` | [`reports/controls_and_segments_output.txt`](reports/controls_and_segments_output.txt) (controls & `SYNTH A–E` log) | `CIA_KRYPTOS_SCULPTURE_1990` | `df52f829faa80ccf...` · `exit 0` |
| `EVID-006` | `INGEST` | [`src/k4_open_p22_and_m10.cpp`](src/k4_open_p22_and_m10.cpp) (E2E M10 classical sweeps, 0 warnings) | `CIA_KRYPTOS_SCULPTURE_1990` | `d9207a792f3fffd9...` · `exit 0` |
| `EVID-007` | `INGEST` | [`reports/open_p22_and_m10_output.txt`](reports/open_p22_and_m10_output.txt) (M10 + Quagmire/CTAK/PTAK log) | `CIA_KRYPTOS_SCULPTURE_1990` | `006b68121dec5429...` · `exit 0` |
| `EVID-008` | `INGEST` | [`evidence/kw_alphabets.txt.gz`](evidence/kw_alphabets.txt.gz) (decompressed `130,403` A–Z permutations) | `CIA_KRYPTOS_SCULPTURE_1990` | `35722b0c69fe7417...` · `exit 0` |
| `EVID-009` | `FEASIBILITY` | [`audits/EVID-009_gate_cipher.json`](audits/EVID-009_gate_cipher.json) (`N=97`, `V=26`, `IC=0.03608`, `U=11.57`, `8.384×`) | `CIA_KRYPTOS_SCULPTURE_1990` | `ef8cd063eb78819a...` · `PROCEED_TO_CALIBRATED_SOLVER` |
| `EVID-010` | `adjudicate` | [`audits/EVID-010_adjudicate_ach.json`](audits/EVID-010_adjudicate_ach.json) ([`audits/ach_case.json`](audits/ach_case.json), `6` items, `2` roots) | `CIA_KRYPTOS_SCULPTURE_1990` + `SMITHSONIAN_RR_AUCTION_2025_2026` | `2fdf8e5f81fad1c5...` · **`PASS`** |
| `EVID-011` | `integrity` | [`audits/EVID-011_integrity_full-audit.json`](audits/EVID-011_integrity_full-audit.json) ([`audits/publication_manifest.json`](audits/publication_manifest.json)) | 2 Independent Roots | `d2dbdbc976a1a7ed...` · **`PASS`** |
| `EVID-012` | `adjudicate` | [`audits/EVID-012_adjudicate_publication-gate.json`](audits/EVID-012_adjudicate_publication-gate.json) (`0` violations) | 2 Independent Roots | `1886ba92d965bcdd...` · **`ELIGIBLE_WITH_MANDATORY_CAVEATS`** |

*(Secondary Voynich audit artifacts outside K4's `uncover_case`: external canonical `ZL.txt` [`ZL3b`, voynich.nu, SHA-256 `bf5b6d4ac1e3a51b...`], [`src/voynich_singulion_check.py`](src/voynich_singulion_check.py) `ef8136c76f825c3e...`, [`reports/voynich_singulion_output.txt`](reports/voynich_singulion_output.txt) `500f925d95fbce50...`.)*

### 1.2 All Five `uncover` v4.0.0 Blood Gate Verdicts

| Gate Command | Exit | Verdict | Receipt & Key Verified Fields |
| :--- | :---: | :--- | :--- |
| `uncover evidence verify` | `0` | **`PASS_CUSTODY_INTACT`** | [`audits/evidence_verify.json`](audits/evidence_verify.json) (`records_count: 12`, `checked_outputs: 12`, `mismatches: []`) |
| `uncover adjudicate ach` (`EVID-010`) | `0` | **`PASS`** | [`audits/EVID-010_adjudicate_ach.json`](audits/EVID-010_adjudicate_ach.json) (`valid: true`, `raw_evidence_count: 6`, `unique_root_sources: 2`, `leading_hypothesis: "H1"`) |
| `uncover integrity full-audit` (`EVID-011`) | `0` | **`PASS`** | [`audits/EVID-011_integrity_full-audit.json`](audits/EVID-011_integrity_full-audit.json) (`independent_root_count: 2`, `claim_count: 5`, `NOVELTY_UNVERIFIED`, `violation_count: 0`) |
| `uncover report-check` | `0` | **`PASS_REPORT_PREFLIGHT`** | [`audits/report_check.json`](audits/report_check.json) (`cited_evidence_ids: EVID-001..009`, `blocking_issues: []`, `warnings: []`) |
| `uncover adjudicate publication-gate` (`EVID-012`) | `0` | **`ELIGIBLE_WITH_MANDATORY_CAVEATS`** | [`audits/EVID-012_adjudicate_publication-gate.json`](audits/EVID-012_adjudicate_publication-gate.json) (`independent_root_count: 2`, `ach_unique_root_sources: 2`, `prohibited_phrases_found: []`, `violation_count: 0`) |

### 1.3 Orthogonal 2-Root Deduplicated Heuer ACH Matrix (`EVID-010`)

Per M16 Round 1 defect D6 remediation, all internal computational items (`E1`–`E5`) collapse under the single physical root **`CIA_KRYPTOS_SCULPTURE_1990`** (`dedup_w = credibility / 5`), external plaintext existence confirmation (`E6`) stands under **`SMITHSONIAN_RR_AUCTION_2025_2026`** (`dedup_w = credibility / 1`), and redundant mod-2 item `E7` was removed from ACH (while crediting Bean 2021 and Patrick 2026 in [`PRIOR_ART.md`](PRIOR_ART.md) and source lineage with `counted_as_independent_corroboration: false`), yielding exact parity **`unique_root_sources == independent_root_count == 2`**:

| Hypothesis ID | Role | Weighted Inconsistency (Lower Wins) | Weighted Consistency | Inconsistent Items | Adjudication Status |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **`H1`** | `primary` | **`0.0000`** | **`2.1140`** | `0` | **Leading Hypothesis** (2-adic wraparound-suppressing structural constraint) |
| **`H4_CLASSICAL_TESTED`** | `alternative` | `0.7840` | `0.0000` | `3` | Eliminated within declared `d=0` / 130,403-KW tested scope |
| **`H2_NULL`** | `null` | `0.9660` | `1.3460` | `3` | **Explicitly Retained Open Competing Hypothesis** until K4 algorithm is disclosed |
| **`H3_HOAX`** | `deception` | `3.2620` | `0.0000` | `5` | Refuted by 1990 sculpture carving, cribs, and Smithsonian/RR Auction attestation |

---

## 2. Primary Finding: The 2-Adic Modular Collision Tower `(C_i + 7i) mod 2^k`

### 2.1 Exact Combinatoric Model & Observed Tower Table (`EVID-002`, `EVID-003`, `EVID-005`)

Let $C_i \in \{0,\dots,25\}$ (`A=0..Z=25`) denote K4's ciphertext at 0-based index $i \in \{0,\dots,96\}$:
```text
OBKRUOXOGHULBSOLIFBBWFLRVQQPRNGKSSOTWTQSJQSSEKZZWATJKLUDIAWINFBNYPVTTMZFPKWGDKZXTJCDIGKUHUAUEKCAR
```
Jim Sanborn's 24 official crib letters (`EASTNORTHEAST` at `21..33`, `BERLINCLOCK` at `63..73`) consist of 13 unique letters with exact multiplicity profile `{1: 4, 2: 7, 3: 2}`: 4 singletons (`B, H, I, K`), 7 pairs (`A, C, L, N, O, R, S`), and 2 triples (`E` at `{21, 30, 64}`; `T` at `{24, 28, 33}`). That yields **11 independent degrees of freedom** ($7\times 1 + 2\times 2 = 11$) and 13 total equal-plaintext letter pairs ($7\times 1 + 2\times 3 = 13$).

For any modulus $m \ge 2$ and slope $b \in \{0,\dots,m-1\}$, define the 11-DOF independent collision statistic $H(m,b) = \sum_{p} (k_p - U_p)$, where $U_p$ is the number of distinct residues of $(C_i + b\cdot i) \bmod m$ among the $k_p$ crib occurrences of letter $p$. Under i.i.d. $\mathrm{Uniform}(\{0,\dots,m-1\})$ residues (treating the 7 pairs and 2 triples with exact occupancy moments rather than a naive binomial approximation), each pair contributes $E_2 = 1/m$, $\mathrm{Var}_2 = (1/m)(1-1/m)$, and each triple contributes $E_3 = 3/m - 1/m^2$, $\mathrm{Var}_3 = 3/m + 1/m^2 - E_3^2$, giving the exact closed-form expectation:
$$E_{\text{exact}}(m) = 7\left(\frac{1}{m}\right) + 2\left(\frac{3}{m} - \frac{1}{m^2}\right) = \frac{13}{m} - \frac{2}{m^2}$$
verified to `< 10⁻¹⁴` against brute-force rational enumeration over all $m^k$ tuples (and matching exact `fractions.Fraction` occupancy moments across all $m = 2..80$).

| Modulus $m$ | Slope $b$ | Alphabet | 11-DOF Hits | 13-Pair Hits | Exact Null $E_{\text{exact}}$ | Exact Null $\sigma_{\text{exact}}$ | $z_{\text{exact}}$ | Challenger 500k Emp. $P(H \ge \text{obs})$ | Role / Notes |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`2`** | `7` (`≡1`) | `AZ` | **`11 / 11`** | `13 / 13` | `6.000000` | `1.457738` | `3.429972` | `5.08×10⁻⁴` | Base mod-2 layer (Patrick 2026) |
| **`4`** | `7` (`≡3`) | `AZ` | **`9 / 11`** | `11 / 13` | `3.125000` | `1.411449` | `4.162390` | `1.54×10⁻⁴` | 2-adic level $k=2$ |
| **`8`** | `7` | `AZ` | **`8 / 11`** | `9 / 13` | `1.593750` | `1.135154` | `5.643508` | **`1.20×10⁻⁵`** | 2-adic level $k=3$ (rarest single level) |
| **`16`** | `7` | `AZ` | **`6 / 11`** | `7 / 13` | `0.804688` | `0.851795` | **`6.099249`** | **`3.60×10⁻⁵`** | **`#1` of `3,239` (`hi >= 4`)** |
| **`32`** | `7` | `AZ` | **`4 / 11`** | `5 / 13` | `0.404297` | `0.619801` | `5.801383` | `4.94×10⁻⁴` | Tied with alternate lift `b=23` |
| **`32`** | `23` | `AZ` | **`4 / 11`** | `4 / 13` | `0.404297` | `0.619801` | `5.801383` | — | Alternate mod-32 lift of `b=7 mod 16` |
| **`64`** | `7` | `AZ` | **`3 / 11`** | `4 / 13` | `0.202637` | `0.444472` | `6.293676`† | `1.37×10⁻³` | †See finite-alphabet calibration note below |
| **`13`** | `7` | `AZ` | **`0 / 11`** | `0 / 13` | `0.988166` | `0.960233` | `-1.029089` | — | Negative control (mod-26 odd factor) |
| **`26`** | `7` | `AZ` | **`0 / 11`** | `0 / 13` | `0.497041` | `0.692978` | `-0.717254` | — | Negative control (full mod-26) |
| **`2..16`** | `7` | `KA` | **`6, 3, 2, 1`** | — | `6.00, 3.13, 1.59, 0.80` | — | Null | — | `KRYPTOS` keyed alphabet control |

- **Pre-Specified Scalar 2-Adic Tower (`m ∈ {2, 4, 8, 16}`, `b = 7`):** `sum_hits_16 = 34 / 44`, `sum_z_exact16 = 19.335119`.
- **Bean (2021) Cyclic Mod-26 Crib Pair Distance Sum:** Independently reproduced as **`47`** across all 13 equal-plaintext crib pairs (`A:1, C:3, E:1+7+8, L:4, N:3, O:11, R:0, S:1, T:4+3+1`, `EVID-005`).

> **Methods Note on Finite-Alphabet Calibration (`m > 26`):** `z_exact` is a deterministic `Uniform(m)` test statistic calibrated empirically by shuffling K4's actual 97-character multiset (`C_i ∈ {0..25}`). Independent challenger probing (`500,000` `xoshiro256**` shuffles) confirmed that for the primary 2-adic tower (`m ∈ {2, 4, 8, 16}`), analytical and empirical permutation moments agree within **`0.1%–2.1%`** (`m=16`: `E_exact = 0.8047` vs `E_emp = 0.8217`, `z_exact = 6.099` vs `z_emp = 6.025`). However, for `m > 26` (where `C_i` occupies only 26 of `m` residues before adding `b·i`), finite-alphabet sparsity elevates the empirical collision mean by **`+21.1%`** at `m = 64` (`E_emp = 0.2454` vs `0.2026`, `sd_emp = 0.4871` vs `0.4445`), inflating `z_exact(64, 7) = 6.294` above its true permutation-null score `z_emp = 5.655`. Accordingly, we do **not** claim `m = 64` is statistically stronger than `m = 16` or `m = 8`: empirically, **`m = 8` (`p ≈ 1.2×10⁻⁵`) and `m = 16` (`p ≈ 3.6×10⁻⁵`) are 38×–114× rarer than `m = 64` (`p ≈ 1.37×10⁻³`)**.

### 2.2 1,000,000-Shuffle Look-Elsewhere Certification (`EVID-003`)

All p-values below use the conservative **Phipson-Smyth** exact permutation bound $p_{\text{PS}} = (k + 1) / (N + 1)$ (`mt19937_64` in [`src/k4_2adic_certify_v2.cpp`](src/k4_2adic_certify_v2.cpp), independently replicated within `|Z| <= 1.15` by a fresh-seed `xoshiro256**` 500k probe):

| Certification Suite & Hypothesis Tested | Observed Count | Phipson-Smyth $p_{\text{PS}}$ | Notes |
| :--- | :---: | :---: | :--- |
| **A1.** Pre-specified `AZ` (16 slopes): `sum_hits >= 34` | `9 / 1,000,000` | `1.00×10⁻⁵` | Exact 4-level tower (`m=2..16`) |
| **A2.** Pre-specified `AZ+KA` (32 slopes): `sum_hits >= 34` | `14 / 1,000,000` | `1.50×10⁻⁵` | Controls for testing both `AZ` and `KA` |
| **A3.** Pre-specified `AZ` (16 slopes): `sum_z_exact >= 19.335` | `6 / 1,000,000` | **`7.00×10⁻⁶`** | Primary crib-only `AZ` bound |
| **A4.** Pre-specified `AZ+KA` (32 slopes): `sum_z_exact >= 19.335` | `11 / 1,000,000` | **`1.20×10⁻⁵`** | Primary crib-only `AZ+KA` bound |
| **A5.** Joint `AZ`: `sum_z_exact >= 19.335` **AND** `blind r16 >= 0.5586` | **`0 / 1,000,000`** | **`1.00×10⁻⁶`** | Zero hits in 1M shuffles |
| **A6.** Joint `AZ+KA`: `sum_z_exact >= 19.335` **AND** `blind(r8 OR r16)` | **`0 / 1,000,000`** | **`1.00×10⁻⁶`** | Primary joint tower + blind bound |
| **B1.** Single-modulus `m=2..16` (135 `AZ`): `max_z >= 6.099` / `+ t_blind >= t16` | `851 / 1M` / `12 / 1M` | `8.52×10⁻⁴` / **`1.30×10⁻⁵`** | Scale-invariant $t = r\sqrt{(m-2)/(1-r^2)}$ |
| **B2.** Single-modulus `m=2..16` (270 `AZ+KA`): `max_z >= 6.099` / `+ t_blind >= t16` | `1,719 / 1M` / `18 / 1M` | `1.72×10⁻³` / **`1.90×10⁻⁵`** | `argmax` == `EXISTS` identically |
| **B3.** Wide scan `m=2..80` (3,239 `AZ`, `hi >= 6`): `max_z` / `+ t_blind` | `288 / 100k` / `4 / 100k` | `2.89×10⁻³` / **`5.00×10⁻⁵`** | `(16,7)` is K4's unique `#1` `argmax` |
| **B4.** Wide scan `m=2..80` (3,239 `AZ`, `hi >= 4`): `max_z` / `+ t_blind` | `12,004 / 100k` / `151 / 100k` | `0.12005` / **`0.001520`** | Challenger `EXISTS` ref: `184/100k` (`0.00185`) |
| **B5.** Wide scan `m=2..80` (3,239 `AZ`, `ANY hi`): `max_z` / `+ t_blind` (single `argmax`) | `51,086 / 100k` / `536 / 100k` | `0.51086` / `0.005370`\* | \*Challenger apples-to-apples `EXISTS (m,b)` = **`1,147/100k` (`p_PS = 0.01148`)** |

### 2.3 Prior Art Attribution

See [`PRIOR_ART.md`](PRIOR_ART.md) for the full timestamped audit:
- **Richard Bean** (*"Cryptodiagnosis of Kryptos K4"*, *HistoCrypt* 2021; Nov 2024 Autoclave slides) documented K4's unusually low cyclic mod-26 crib distance sum (`47`) and non-periodic diagnostics.
- **Colin Patrick** (*"Odd and Even in the K4 Cribs"*, `kryptosbot.com/crib-parity/`, Oct/Dec 2026) formalized the base mod-2 crib-parity alignment `(C_i + i) mod 2` (`13/13` equal-letter crib pairs, Lean-verified, 1-in-205 after look-elsewhere) and maintained the public `53.1B+` classical elimination record.
- **equalmuse** (`zenn.dev`, Dec 23, 2026) noted a within-crib shift spacing that failed `1/5` across cribs; our analysis shows the apparent `EASTNORTHEAST` vs `BERLINCLOCK` offset is a letter-set composition effect.

---

## 3. Blind 73-Character Non-Crib Holdout, Invariance & Controls

### 3.1 Pylos-Style Blind Holdout on the 73 Unseen Positions (`EVID-003`)

Holding the 24 crib positions strictly separate as the sole training map (`pred[r]` accumulates standard English unigram weights split across each crib letter's observed residues), we evaluate the **73 unseen non-crib positions** (`0..20`, `34..62`, `74..96`) after subtracting the exact marginal-convolution baseline:
$$\text{exp}[r] = \frac{1}{|S|} \sum_{k=0}^{m-1} \#\{i \in S : C_i \equiv r-k \pmod m\}\cdot \#\{i \in S : b\cdot i \equiv k \pmod m\}$$
Subtracting $\text{exp}[r]$ removes all artifactual bias from K4's non-uniform ciphertext letter counts and index coverage.

- **Strict 4-Way Indexing Invariance Self-Check (`0/1-based` × `A=0/A=1`):** **`PASS` (`delta < 10⁻¹²` across all statistics; challenger verified `<= 3.33×10⁻¹⁶` across all 4 conventions and `<= 1.67×10⁻¹⁶` across all 256 cyclic shifts at `m = 16`).**

| Level (Slope `b`) | Observed Blind Stat | Scale-Invariant $t$ | Frozen-Crib 1M-Shuffle Count | Frozen-Crib $p_{\text{PS}}$ | Exact Fine-Bit Test / Notes |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`m = 4` (`b = 3`)** | `r4 = +0.943229` | `4.016116` | `32,523 / 1,000,000` | `0.032524` | All 4 mod-4 buckets |
| **`m = 8` (`b = 7`)** | `r8 = +0.790674` | `3.163392` | `12,555 / 1,000,000` | **`0.012556`** | `fine_cos = 0.768051` (`2^4` sign-flip `p = 0.187500`) |
| **`m = 16` (`b = 7`)** | `r16 = +0.558557` | `2.519611` | `17,313 / 1,000,000` | **`0.017314`** | `r8 OR r16`: `27,650/1M` (`0.027651`); **`r8 AND r16`: `2,218/1M` (`0.002219`)** |
| **Bit-3 `fine16_cos`** | `+0.447821` | — | `114,150 / 1,000,000` | **`0.114151`** | Exact `2^8` dot sign-flip `p = 7/256 = 0.027344`; strictly index-invariant |
| **Bit-4 `fine32_cos`** | `+0.064939` | `2.486110` (`r32=0.4133`) | — | — | Exact `2^16` dot sign-flip `p = 0.363281` (**noise floor**; `b=23`: `fine_cos = 0.0619`, `p = 0.3320`) |

### 3.2 Three-Segment Consistency & Zero-Frequency-Table Majority-Bucket Controls (`EVID-005`)

Every single one of K4's **three disjoint unseen segments** shows positive excess correlation across `m = 4, 8, 16` and positive bias under **unbiased zero-frequency-table** majority buckets (`coll5 = {2, 3, 6, 8, 15}`, the exact 5 mod-16 buckets with a repeated-letter crib collision vs opposite `{0, 7, 10, 11, 14}`; `all8 = {2, 3, 5, 6, 8, 9, 12, 15}`, all 8 crib-majority mod-16 halves with zero ties vs `{0, 1, 4, 7, 10, 11, 13, 14}` — permanently replacing Round 1's retired post-hoc `prim6`):

| Unseen Segment | Length ($n$) | `r4` | `r8` | `r16` | Unbiased `coll5` (`pos vs opp`, Binom $p$) | Unbiased `all8` (`pos vs opp`, Binom $p$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Seg 1 `[0..20]`** | `21` | `+0.7199` | `+0.7704` | `+0.6151` | `10 vs 5` (`p = 0.15088`) | `12 vs 9` (`p = 0.33181`) |
| **Seg 2 `[34..62]`** | `29` | `+0.5295` | `+0.5744` | `+0.4268` | `13 vs 8` (`p = 0.19166`) | `17 vs 12` (`p = 0.22913`) |
| **Seg 3 `[74..96]`** | `23` | `+0.4141` | `+0.2783` | `+0.1309` | `7 vs 5` (`p = 0.38721`) | `13 vs 10` (`p = 0.33882`) |
| **ALL 73 Non-Crib** | **`73`** | **`+0.9432`** | **`+0.7907`** | **`+0.5586`** | **`30 vs 18` (`p = 0.05570`)**\* | **`42 vs 31` (`p = 0.12082`)**\* |

*\*Challenger 500k exact permutation checks confirmed near-50/50 marginal-convolution baselines (`p0 = 0.50285` for `coll5`, perm `p_PS = 0.05274`; `p0 = 0.50160` for `all8`, perm `p_PS = 0.12533`).*

### 3.3 Negative Controls (`KA`, Wrong Sign, `K1–K3`) & Synthetic Benchmarks (`SYNTH A–E`) (`EVID-005`)

All `K1`–`K4` and `SYNTH A–E` controls are scored with exact rational (`fractions.Fraction`) general multiplicity moments (`exact_moments_for_mults` in [`src/k4_controls_and_segments.py`](src/k4_controls_and_segments.py)). *(Note from M16 Minor Finding 4: `K3_PT` in `src/k4_controls_and_segments.py:21` contains two transcription typos past index 138, with zero impact because `eval_ctrl` slices strictly `[:97]`, verified 100% exact against `K1`, `K2`, and `K3`.)*

| Control / Benchmark | Best `(m, b)` in `m = 2..16` | Exact `best_z` | Blind `r73` | Best 2-Adic Tower `(m=2,4,8,16)` | Interpretation & Algebraic Identity Disclosures |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`K4 REAL` (AZ target)** | `(m=16, b=7)` [`6/11`] | **`6.10`** | **`+0.5586`** | `(11, 9, 8, 6)` (`b=7`) | Primary target signal |
| `K4 KA` (`m=16 / m=8, b=7`) | — | Null | `-0.1474 / +0.2623` | `1/11` (`m=16`), `2/11` (`m=8`) | Collapses under `KRYPTOS` keyed alphabet |
| `K4 AZ (C + i) mod 8` (wrong sign) | — | Null | `+0.2379` | `3/11` | Wrong sign collapses |
| `K4 AZ (C + 0i) mod 8` (`RAW C`) | — | Null | `0.0000`† | `1/11` | †**Identity:** `b = 0` forces `exc ≡ 0` identically |
| `K1 REAL` (63 chars, crib `21..33`) | `(m=7, b=5)` [`2/3`] | `2.28` | `-0.4287` | `(2, 2, 1, 1)` (`b=9`) | Null (no 2-adic tower) |
| `K2 REAL` (first 97, K4 crib idx) | `(m=16, b=0)` [`7/10`] | `7.10` | `0.0000`† | `(8, 8, 8, 7)` (`b=0`) | Period-8 `ABSCISSA` gives `b=0`; †`b=0 => exc ≡ 0` |
| `K3 REAL` (first 97, K4 crib idx) | `(m=16, b=2)` [`3/9`] | `2.54` | `-0.2474` | `(6, 4, 3, 3)` (`b=2`) | Transposition cipher; null blind `r` |
| `SYNTH A: (perm[P] - 7i) mod 26` | `(m=13, b=7)` [`11/11`] | `10.74` | `+0.7755` | `(11, 6, 3, 3)` (`b=3`) | Mod-26 wraparound destroys tower above `m=2`, peaks at `m=13` |
| `SYNTH B: (perm[P] + ((i-1)%8)) mod 26` | `(m=16, b=7)` [`8/11`] | `8.45` | `+0.8105` | `(11, 10, 10, 8)` (`b=7`) | Small-amplitude shift suppresses wraparound -> reproduces `(16,7)` |
| `SYNTH C: exact 4-bit (f(P)-7i) mod 16` | `(m=16, b=7)` [`11/11`] | `11.97` | `+0.9052` | `(11, 11, 11, 11)` (`b=7`) | Exact 4-bit linear structure |
| `SYNTH D: noisy 4-bit (72% mod 16)` | `(m=16, b=7)` [`9/11`] | `9.62` | `+0.6334` | `(11, 10, 9, 9)` (`b=7`) | Partial 4-bit preservation matches K4 profile |
| `SYNTH E: mod-2 only (even key - i)` | `(m=2, b=1)` [`11/11`] | `3.43` | `+1.0000`‡ | `(11, 5, 4, 2)` (`b=5`) | Peaks cleanly at `m=2`; ‡**Identity:** `m=2` forces `r = ±1` |

---

## 4. M16-Remediated Classical Cipher Eliminations & M10 Controls (`EVID-006`, `EVID-007`, `EVID-008`)

Per M16 Round 1 defect D4, every classical elimination claimed in this dossier is backed by a single zero-warning, portable C++20 binary ([`src/k4_open_p22_and_m10.cpp`](src/k4_open_p22_and_m10.cpp)) and its immutable stdout log ([`reports/open_p22_and_m10_output.txt`](reports/open_p22_and_m10_output.txt)) over `130,403` unique valid 26-letter keyword alphabets ([`evidence/kw_alphabets.txt.gz`](evidence/kw_alphabets.txt.gz), `0` malformed lines; contains `AZ` and `KA`). All earlier exploratory sweeps lacking persisted stdout logs were strictly excluded from our claims.

1. **Exact Algebraic Periodic Bijection Impossibility (`P = 2..26`):** For any periodic polyalphabetic substitution of period $P$ over *any* 26-letter alphabet (any mode or shift), direct crib-pair function/injectivity witnesses algebraically eliminate **13 periods**:
   $$P \in \{2, 3, 4, 5, 6, 7, 9, 10, 14, 15, 17, 21, 25\}$$
   leaving **12 algebraically open periods**: $P \in \{8, 11, 12, 13, 16, 18, 19, 20, 22, 23, 24, 26\}$.
2. **End-to-End M10 Positive Controls (Full `130,403`-Keyword Outer Loop):** Every production evaluator (`eval_quag`, `eval_ctak`, `eval_ptak`) passed end-to-end recovery over the full `130,403`-keyword loop (**4/4 `PASS`**; additionally independently stress-tested on **640/640** planted synthetic ciphertexts across every mode, pairing, pattern, and boundary lag with `max IC error = 4.96×10⁻¹³`):
   - `M10-A Quagmire P=22 (KA / BERLIN)`: `recovered = 1 (covered IC = 0.07076) -> PASS`
   - `M10-B CTAK L=7 (KA / BERLIN / KA, Vig)`: `recovered = 1 (dec IC = 0.06717) -> PASS`
   - `M10-C PTAK L=7 (KA / BERLIN / KA, Vig)`: `recovered = 1 (dec IC = 0.07109, full24 = 1) -> PASS`
   - `M10-D CTAK/PTAK L=7 (KA / BERLIN / KA, VBf mode=2)`: `ctak = 1, ptak = 1 (full24 = 1) -> PASS`
3. **Open Quagmire Sweep (`130,403` KWs × `5` Pairings × `2` Modes `{Vig, Bft}`, `d = 0`):** Covers Quagmire I–III and restricted Quagmire IV with `>= 1` fixed alphabet in `{AZ, KA}` or `(KW, KW)` (note `VBf` is algebraically equivalent to `Vig` for periodic shifts):
   - **`P ∈ {8, 11, 12, 13, 16, 18, 19, 20, 22, 23, 24}` (including previously omitted `P = 22`):** **`0` crib-consistent solutions** at every single period.
   - **`P = 26`:** `39,904` crib-consistent configurations (only 1 same-residue crib pair exists mod 26: indices `21` and `73`), `3` with covered `IC >= 0.055`, **`0` with covered `IC >= 0.060`**, maximum covered `IC = 0.05714` (`OVERAGGRESSIVE [KW/KA m=1]`, gibberish plaintext).
4. **2-Alphabet Autokey Sweeps (`130,403` KWs × `25` Patterns × `3` Modes `{Vig, Bft, VBf}`, `d = 0`):** Covers all 7 non-trivial `(Ap, Ac, Ak)` patterns where `>= 1` alphabet lies in `{AZ, KA, AZ_REV, KA_REV}` or `(KW, KW, KW)` (plus challenger-confirmed `0` hits across all `64` fixed-only triples in `{AZ, KA, AZ_REV, KA_REV}^3`):
   - **CTAK (`L = 1..25`):** `244,505,625` configurations -> **`0` exact crib matches**, **`0` within 1 miss**, **`0` within 2 misses**.
   - **PTAK (`L = 1..9`):** `88,022,025` configurations -> **`0` exact crib matches (`full_24_cribs_match = 0`)**, **`0` within 1 miss**, `588` within 2 misses (all at `L = 9` where `tot = 6`, i.e., `4/6` matches; `0` match all 24 cribs).
5. **Explicit Scope Boundary:** Unrestricted two-keyword Quagmire IV (both `Ap` and `Ac` distinct arbitrary keywords), non-zero indicator shifts `d != 0`, PTAK lags `L >= 10`, arbitrary non-dictionary 26-letter permutations, external running keys, and multi-stage transposition + substitution hybrids remain outside this tested scope.

---

## 5. Independent M16 Peer-Verification Audit Trail (Round 1 `FAIL` → Round 2 `PASS_WITH_CAVEATS`)

Following the `adjudicate-ach-holdout` M16 Read-Only Peer-Verifier protocol under neutral **`Id: NULL`** anti-sycophancy masking (complete audit log in [`audits/M16_PEER_REVIEW.md`](audits/M16_PEER_REVIEW.md)), this study underwent two full adversarial review rounds plus two independent from-scratch Challenger audits (`xoshiro256**` 500k Monte Carlo and 640-case planted-ciphertext + Voynich `N=227` audits):

| Defect | Round 1 (`FAIL`) Finding | M1 Remediation Verified on Disk | Round 2 (`Id: NULL`) Status |
| :---: | :--- | :--- | :---: |
| **D1** | Naive binomial moments, unaligned tower/KA bounds, undisclosed `m=32, b=23` lift | Exact 7-pair+2-triple moments (`E = 13/m - 2/m^2`), pre-specified `sum_z_exact16` across `AZ` & `AZ+KA`, Phipson-Smyth bounds, `(32, 23)` disclosed (`EVID-002`, `EVID-003`) | **CLOSED** |
| **D2** | Index-sensitive fine cosine & unaligned `m=2..80` look-elsewhere | Strict 4-way indexing invariance (`delta < 10⁻¹²`), index-invariant `fine16_cos = 0.447821` (`p_PS = 0.114151`), aligned scale-invariant blind `t`-stat (`EVID-002`, `EVID-003`) | **CLOSED** |
| **D3** | Post-hoc `prim6` bucket selection; missing `K1–K3`/`SYNTH A–E` controls & `b=0`/`m=2` notes | Retired `prim6`; added unbiased `coll5`/`all8`, exact `Fraction` moments across `K1–K4` & `SYNTH A–E`, clean `SYNTH E` seed, Bean sum `47`, explicit `b=0`/`m=2` identities (`EVID-004`, `EVID-005`) | **CLOSED** |
| **D4** | Missing `P=22`, `P=14,15` dead code, unlogged sweeps, broad Quagmire IV wording | Consolidated portable zero-warning `k4_open_p22_and_m10.cpp` covering `P=22`, `4/4` full-loop M10 controls, K4 CTAK/PTAK, narrowed wording, dropped all unbacked sweeps (`EVID-006..008`) | **CLOSED** |
| **D5** | Failed ledger runs (`EVID-009/010`), stale `inputs_sha256`, empty `unknowns.json` | Clean `uncover init`, populated `sources.json`/`claims.json`/`unknowns.json` (`UNK-001..003`), `12/12` `exit_code == 0`, 100% live SHA-256 parity (`PASS_CUSTODY_INTACT`) | **CLOSED** |
| **D6** | ACH single-root inflation (`5` roots) & `E7` mod-2 double-counting | Collapsed `E1..E5` under `CIA_KRYPTOS_SCULPTURE_1990`, `E6` under `SMITHSONIAN_RR_AUCTION_2025_2026`, removed `E7` (`unique_root_sources == independent_root_count == 2`) (`EVID-010`) | **CLOSED** |

- **M16 Round 2 Verdict:** **`PASS_WITH_CAVEATS`** (`APPROVE`; Forensic Integrity: **`CLEAN`**; 0/4 diff lines across freshly recompiled C++20/Python full-suite replays; 5/5 Blood gates `PASS`). All 5 Minor non-blocking carry-forward notes are incorporated directly into this dossier and [`audits/M16_PEER_REVIEW.md`](audits/M16_PEER_REVIEW.md).

---

## 6. Full 10-Mystery Feasibility & Ethics Triage Table (as of 29 December 2026)

Every mystery in the original request was evaluated against strict mathematical feasibility (`uncover gate`), primary-source custody, and **Zero Vigilante Naming** (never accusing living or private individuals):

| # | Mystery | Verified Status (29 Dec 2026) | Feasibility / Ethical Gate | Verified Local Artifacts & Quantitative Evidence | Triage Verdict |
| :---: | :--- | :--- | :--- | :--- | :--- |
| **1** | **Satoshi Nakamoto** | **Unsolved.** Oct 31, 2008 whitepaper; Jan 3, 2009 genesis block; ~1.096M dormant BTC. Media attributions (HBO Oct 2024; NYT Apr 2026) denied and unproven; Craig Wright claims rejected by courts; zero cryptographic signatures from early keys. | **BLOCKED — Zero Vigilante Naming + No Public Cryptographic Proof.** Naming living private individuals violates ethics policy; stylometry is circumstantial only. | None needed (ethical & epistemic hard stop). | **Skip (Ethics Gate)** |
| **2** | **Voynich Manuscript** (Beinecke MS 408) | **Undeciphered.** Early 15th-c. vellum (~240 pp.). **Layfield & Davis** (*Digital Medievalist* 19, July 10, 2026) proposed "singulion" structure via LSA; **Nick Pelling** (*Cipher Mysteries*, Dec 6, 2026) claimed LSA proved "BSAAFU" bifolium-side re-keying. | **Structural / Codicological Audit Only** (phonetic decipherment infeasible without bilingual/external anchor). | Canonical `ZL3b` (`voynich.nu`, SHA-256 `bf5b6d4a...`), [`src/voynich_singulion_check.py`](src/voynich_singulion_check.py), [`reports/voynich_singulion_output.txt`](reports/voynich_singulion_output.txt). **See §6.1 below:** Herbal Q1–7 has `16/47` (`16/46` excl. `f1`) cross-scribe/Currier A↔B facing pairs (`3.26×` TF-IDF drop), while homogeneous Q13 (`n=4`) & Q20 (`n=5`, `n=4`) show monotonic `int > diag > ext` AND `confoliate > ext`, refuting Pelling's Dec 6 premise. | **Secondary Verified Bonus Audit** (codicology only) |
| **3** | **Cicada 3301 Liber Primus** | **LP2 Unsolved.** 75 runic pages (May 2014); last PGP-signed message Apr 2017 (`7A35090F`). LP1 (`00–16`, 17 pp.) solved (Gematria Primus + Vigenère); LP2 (`17–74`, ~56 pp.) remains unbroken. | **High-Entropy / Missing-Key Barrier.** Uniform 29-rune distribution indicates missing running-key/book/OTP or unrecovered OutGuess passphrase. | Audited Kris Yotam 2026 archive (`runes-text.txt` `5e0003aa...`, `master.txt` `e21743cc...`). Direct IC audit (uniform `1/29 = 0.03448`): LP1 (`3,059` runes) `IC = 0.03858` (p.1 `0.06403`); LP2 (`12,874` runes in `master.txt`; `13,136` in `runes-text.txt`) **`IC = 0.03448`** (flat to 5 decimals). | **Deprioritized (Flat IC / Missing Key)** |
| **4** | **D.B. Cooper** | **Unsolved.** Nov 24, 1971 Flight 305 hijacking (`$200k` ransom). FBI suspended active probe in 2016; Nov 2024 McCoy parachute publicity reported returned by FBI in Feb 2026 with no confirmed match. | **BLOCKED — Physical Custody + Zero Vigilante Naming.** Physical evidence (tie particles, partial DNA) held by FBI; no breakable public dataset. | None (physical forensic bottleneck). | **Skip (Physical Cold Case)** |
| **5** | **1987 Max Headroom Intrusion** | **Unsolved.** Nov 22, 1987 Chicago WGN-TV & WTTW analog STL hijackings. Statute expired 1992; 2009 DTV transition ended analog vector; only home VHS recordings survive. | **BLOCKED — Missing RF/Telecom Evidence + Zero Vigilante Naming.** Cannot accuse living suspects from online rumors. | None (evidence gap + ethics stop). | **Skip (Ethics & Evidence Gate)** |
| **6** | **Linear A** | **Undeciphered.** Minoan Crete (ca. 1800–1450 BCE); GORILA + Del Freo & Zurbach (2024) = `1,534` inscriptions / `7,574` signs; Brent Davis (2026) examines non-Greek phonotactics without translation. No bilingual. | **PROCEED_STRUCTURAL_AND_ACCOUNTING_ONLY.** Formulaic short corpus + unknown language family + zero bilingual blocks verifiable phonetic translation. | None (epigraphic ceiling without bilingual). | **Skip (Structural-Only Gate)** |
| **7** | **Indus Valley Script** | **Undeciphered.** Harappan (ca. 2600–1900 BCE); ~4,000–5,000+ short inscriptions (avg ~4–5 signs); `$1M` Tamil Nadu prize announced 2025. Consensus limited to R→L direction, numerals, and slot syntax. | **PROCEED_STRUCTURAL_AND_ACCOUNTING_ONLY (Láng Tier 4).** Ultra-short inscriptions (~4–5 signs) + no bilingual make phonetic readings non-unique. | None (below unicity / no bilingual). | **Skip (Unicity & Bilingual Gate)** |
| **8** | **Kryptos K4** | **Method & Public Plaintext Unsolved.** 1990 CIA sculpture (`97` chars, `24` cribs). Kobek & Byrne found plaintext at Smithsonian (Sept 2025, secret); RR Auction sold archive for `$962,500` to Paradigm (Nov 2025 / disclosed June 2026). | **PASS (`EVID-009`):** `N = 97 > U = 11.57` (`8.38×`, `PROCEED_TO_CALIBRATED_SOLVER`). Strict honesty: **does NOT decrypt K4**; `NOVELTY_UNVERIFIED`. | `EVID-001..012` ([`reports/certify_v2_1M_output.txt`](reports/certify_v2_1M_output.txt), [`reports/controls_and_segments_output.txt`](reports/controls_and_segments_output.txt), [`reports/open_p22_and_m10_output.txt`](reports/open_p22_and_m10_output.txt)). **Primary finding:** `(C_i + 7i) mod 2^k` tower + blind 73-char holdout (`0/1M` joint `AZ+KA`, `p_PS = 1.0×10⁻⁶`) + M10 classical eliminations. | **SELECTED PRIMARY TARGET** |
| **9** | **1990 Isabella Stewart Gardner Museum Heist** | **Unsolved since March 18, 1990.** Boston theft of 13 artworks (`~$500M+` value) in 81 minutes. FBI believes perpetrators deceased; `$10M` recovery reward remains open. | **BLOCKED — Physical Recovery Cold Case + Zero Vigilante Naming.** Requires physical recovery or informant leads, not public computation. | None (physical crime cold case). | **Skip (Physical Cold Case)** |
| **10** | **Jack the Ripper** | **Unsolved.** 1888 Whitechapel canonical five murders (`>100` suspects). Renewed 2024–2025 Aaron Kosminski mtDNA shawl claim remains disputed following *J. Forensic Sci.*'s official Expression of Concern (unverified provenance, contamination, non-unique mtDNA). | **BLOCKED — Destroyed/Unprovenanced 1888 Forensic Evidence.** No chain-of-custody primary physical evidence survives. | None (provenance dead-end). | **Skip (Provenance Dead-End)** |

### 6.1 Secondary Bonus Audit: Voynich Manuscript (`ZL3b`) Singulion & Scribe-Confounding Check

Using strictly read-only stdlib + NumPy code ([`src/voynich_singulion_check.py`](src/voynich_singulion_check.py) → [`reports/voynich_singulion_output.txt`](reports/voynich_singulion_output.txt), zero SciPy) on the public canonical `ZL3b` transcription (`voynich.nu`, `13/05/2025`, SHA-256 `bf5b6d4ac1e3a51b...`, **`226` numbered folios/pages excluding the Rosettes foldout `<fRos>`, `8,029` EVA word types, `38,444` tokens** — independently verified to yield **zero qualitative changes** with `<fRos>` included at `N = 227`, max cosine delta `<= 0.0036`, and across 3 alternative IVTFF parsers):

1. **Herbal Q1–7 (`$Q=A..G`) Scribe & Language Confounding:** Out of `47` consecutive within-quire `v|r` facing spreads (`46` excluding leaf `f1` whose recto `f1r` is tagged `$I=T`), **`16` (`34.0%` / `34.8%`) are cross-scribe and Currier A ↔ Currier B transitions** — specifically **`14` Scribe 1/A ↔ Scribe 2/B** (`Q=D:4, E:2, F:4, G:4`) plus **`2` Scribe 1/A ↔ Scribe 5/B (`$H=5`)** in Quire 6 (`f41v|f42r`, `f47v|f48r`). Cross-scribe facing spreads drop **`3.26×`** in TF-IDF (`0.0665 → 0.0204`) and **`1.91×`** in Raw TF (`0.3531 → 0.1848`), confounding unstratified Herbal Q1–7 facing comparisons.
2. **Homogeneous Single-Scribe Quires Refute Pelling's Dec 6, 2026 "BSAAFU" Premise:** Nick Pelling's *Cipher Mysteries* post asserted that (a) no consistent `interior(1v|2r) > diagonal > exterior(1r|2v)` decay appears across non-central bifolia and (b) confoliate similarity scores worse than both. Direct measurement on the two homogeneous single-scribe quires directly contradicts both premises (while keeping small sample sizes `n = 4, 5` and `$H=@` on `f115r` explicit):

| Homogeneous Quire Subset | Weighting | Interior (`1v\|2r`) | Diagonal | Exterior (`1r\|2v`) | `int > ext` | Monotonic (`int>diag>ext`) | Confoliate (`conf > ext`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Balneological Q13** (`$Q=M`, `n=4`, 100% Scribe 2 / Lang B) | TF-IDF | `0.3997` | `0.3892` | `0.3582` | `3/4` | **YES** | `0.3823` (**YES**) |
| **Balneological Q13** (`n=4`) | Raw TF | `0.7036` | `0.6774` | `0.6230` | `4/4` | **YES** | `0.6725` (**YES**) |
| **Balneological Q13** (`n=4`) | SVD-LSA (`k=100`) | `0.8232` | `0.7989` | `0.7429` | `4/4` | **YES** | `0.8058` (**YES**) |
| **Marginal Stars Q20** (`$Q=T`, `B=2..6`, `n=5`, Scribe 3 / `$H=@` on `f115r`) | TF-IDF | `0.2542` | `0.2051` | `0.1765` | `4/5` | **YES** | `0.2417` (**YES**) |
| **Marginal Stars Q20** (`n=5`) | Raw TF | `0.6128` | `0.5300` | `0.4853` | `4/5` | **YES** | `0.5914` (**YES**) |
| **Marginal Stars Q20** (`n=5`) | SVD-LSA (`k=20` / `k=100`) | `0.8723` / `0.6807` | `0.8247` / `0.5675` | `0.7703` / `0.4834` | `4/5` / `4/5` | **YES** / **YES** | `0.8810` / `0.6781` (**YES**) |
| **Q20 Strictly Non-Facing** (`B=2..5`, `n=4`, excl. gap-facing `f108\|f111`) | TF-IDF / Raw TF | `0.2041` / `0.5739` | `0.1810` / `0.5205` | `0.1708` / `0.4935` | `3/4` / `3/4` | **YES** / **YES** | `0.2143` / `0.5814` (**YES**) |
| **Q20 Strictly Non-Facing** (`n=4`) | SVD-LSA (`k=20` / `k=100`) | `0.8491` / `0.6252` | `0.8344` / `0.5493` | `0.8282` / `0.4970` | `3/4` / `3/4` | **YES** / **YES** | `0.8959` / `0.6677` (**YES**) |

---

## 7. Independent Reproducibility & File Index

Reproduce every SHA-256 check, zero-warning C++20 build (`g++ -std=c++20 -O3 -Wall -Wextra`), Python control suite, M10 classical sweep, and full 1,000,000-shuffle certification byte-for-byte with one command:

```bash
./scripts/reproduce_all.sh          # Full byte-for-byte verification (~90s incl. 1M shuffles)
./scripts/reproduce_all.sh --fast   # Fast deterministic verification (~15s: controls + M10 sweeps)
```

### Repository File Index
- [`README.md`](README.md) — Landing page, key findings, caveats, and quickstart
- [`DOSSIER.md`](DOSSIER.md) — Complete M16-audited forensic dossier & 10-mystery triage table
- [`PRIOR_ART.md`](PRIOR_ART.md) — Timestamped prior-art audit crediting Bean (2021), Patrick (2026), Layfield & Davis (2026), and material gaps
- [`scripts/reproduce_all.sh`](scripts/reproduce_all.sh) — One-command byte-for-byte verification harness (leaves zero build artifacts)
- [`src/`](src/) — Byte-identical `EVID-002/004/006` K4 C++20/Python sources, `voynich_singulion_check.py`, and `generate_k4_exhibit.py`
- [`evidence/`](evidence/) — Canonical [`k4_ciphertext.txt`](evidence/k4_ciphertext.txt) (`EVID-001`) and gzipped [`kw_alphabets.txt.gz`](evidence/kw_alphabets.txt.gz) (`EVID-008`)
- [`reports/`](reports/) — Byte-identical verified M1 stdout logs (`EVID-003/005/007` + Voynich `ZL3b`)
- [`exhibits/kryptos_k4_2adic_exhibit.png`](exhibits/kryptos_k4_2adic_exhibit.png) — High-resolution 2-panel dark-slate visual exhibit (`3000×1650`, 150 DPI)
- [`audits/`](audits/) — `uncover` v4.0.0 Blood custody ledger, ACH matrix, publication manifest, gate receipts, and [`M16_PEER_REVIEW.md`](audits/M16_PEER_REVIEW.md)
