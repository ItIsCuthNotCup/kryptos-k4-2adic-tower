# Kryptos K4 — Waves 1–6 Eliminations & Exact Arbitrary-`26!` Proofs (v2 Addendum)

> **Scope Notice:** Kryptos K4 remains **publicly unsolved** (`UNK-001`, live-verified Dec 29, 2026 against Paradigm, KryptosBot, and Cipher Museum). None of the >15 billion tested configurations or exact arbitrary-`26!` algebraic sweeps below produced a genuine 97-character English decryption. Zero fabricated or overfitted plaintexts are claimed.

---

## 1. Why the `(C_i + 7i) mod 2^k` Tower Alone Cannot Directly Spell the 73 Unseen Characters

Tested directly in [`src/eliminations_v2/k4_seq_order_test.cpp`](src/eliminations_v2/k4_seq_order_test.cpp) ([report](reports/eliminations_v2/k4_seq_order_test.txt)):

- Constrained English quadgram decoding under `(C_i + 7i) mod 16` scores **`-5.6344`** quadgrams/char on real K4 vs. **`-6.2410`** on raw non-crib shuffles (`0/20`, `z = +2.55`), corroborating the blind unigram/bucket excess.
- However, a zero-free-parameter adjacent bigram PMI test controlling for the exact `r16` histogram is flat (**`z = -0.0945, p = 0.5605`**), matching our untransposed English synthetic positive control `SYNTH B` (`z = -0.78`).
- **Interpretation:** Because `mod 16` merges frequent letters into shared residue buckets (`E/H/I → 8`, `O/B/R → 6`, `N/C → 15`) while ~45% of positions deviate at bit 3, the 2-adic tower constrains ~2–3 bits/character rather than uniquely spelling English without the missing upper-bit or masking step.

---

## 2. Complete Waves 1–6 Elimination Matrix

All 12 C++20 programs in [`src/eliminations_v2/`](src/eliminations_v2/) compile with zero warnings under `g++ -std=c++20 -O3 -Wall -Wextra -Werror`. Verified stdout logs are preserved in [`reports/eliminations_v2/`](reports/eliminations_v2/).

| Wave | Source File | Cipher Family & Exact Tested Scope | M10 Control / Proof Type | Verified Result on K4 |
| :--- | :--- | :--- | :--- | :--- |
| **Wave 1A** | [`k4_wave1a_autokey_all_d.cpp`](src/eliminations_v2/k4_wave1a_autokey_all_d.cpp) | **Indicator-invariant (`ALL d = 0..25`) CTAK (`L = 1..24`, <=2 typos) & PTAK (`L = 1..8`)**: `130,403` keywords × 19 `{KW, AZ, KA}` triples × 4 modes (**`8.24 billion`** effective configs: `6.18B` CTAK + `2.06B` PTAK) | CTAK `L=8` `KA/BERLIN/KA` `d=7` **PASS** | **0 exact hits, 0 near hits (`<=2` err)** |
| **Wave 1B** | [`k4_wave1b_2adic_keys.cpp`](src/eliminations_v2/k4_wave1b_2adic_keys.cpp) | **Arbitrary-`26!` (`4×10²⁶` alphabets) `f`-free key schedules**: Sawtooth + Periodic (`261,888` configs, `P=1..12, M=2..32`), 2-Key Additive CRT (`2 ≤ P1 < P2 ≤ 16`), trigger-reset stepped, 31-col copper-plate linear | Exact algebraic union-find & CRT | **0 hits** (sawtooth max `IC97 = 0.04446`; only CRT `(3,13)` injective, `IC97 = 0.03909`) |
| **Wave 2** | [`k4_wave2_hill_rotor_transp_noncomm.cpp`](src/eliminations_v2/k4_wave2_hill_rotor_transp_noncomm.cpp) | Arbitrary-`26!` Hebern single stepping rotor; Hill / Affine-Hill / Stepped-Hill (`2×2, 3×3, 4×4` mod 26, `AZ` & `KA`); Non-commutative 2-layer `KA` Vig/Beau + `AZ` mask (sawtooth, `P2=2..4`, CTAK); **ALL `409,113` Columnar (`W = 2..9`)** × Vig/Beau (`P = 1..14`, `AZ` & `KA`, both orders) | Non-comm `KA` `P=10` + `AZ (i-1)%8` **PASS** (`qg = -4.690`) | **0 hits** |
| **Wave 3A** | [`k4_wave3a_transp_running_poly.cpp`](src/eliminations_v2/k4_wave3a_transp_running_poly.cpp) | `5,372` K3 single/double matrix rotations, `6,844` rail fence/route snakes/block perms (`B = 2..7`), `45,407` `W = 10..24` keyword columnar × Vig/Beau (both orders); Bifid & Trifid (`P = 3..25`, `130,405` squares); K1–K3 running keys (7 modes, fwd & rev) | Exact deterministic | **0 hits** (Bifid best `24`, Trifid best `44`) |
| **Wave 3B** | [`k4_wave3b_2adic_direct_decode.cpp`](src/eliminations_v2/k4_wave3b_2adic_direct_decode.cpp) | **Arbitrary-`26!` Gromark / 2-tap LFSRs** (`B ∈ {8, 10, 16, 26}; L = 4..6`, outer `AZ` & `KA`); Mod-`M` linear folding (`M = 27..32`, `F ∈ {8, 10, 12, 16, 26}`, arbitrary `26!` `f`) | Random-`26!` Base-10 Gromark **PASS** (`IC97 = 0.07109`) | **0 hits** |
| **Wave 4A** | [`k4_wave4a_triangle_poly_2layer_playfair.cpp`](src/eliminations_v2/k4_wave4a_triangle_poly_2layer_playfair.cpp) | `101,184` Triangle / Ping-Pong waves + periodic (arbitrary `26!` `f`); Reverse Non-Commutative (`AZ → KA`); `130,403`-KW Quagmire (`P1 = 2..14`) + `AZ` 2-adic masks; Porta (`16/24` half-alphabet violations — algebraically impossible); Playfair (`130,403` KWs, both parities); 98-char (`? + K4`) `7×14 / 14×7 / 2×49` grids | Exact algebraic / deterministic | **0 hits** |
| **Wave 4B** | [`k4_rk_scan.cpp`](src/eliminations_v2/k4_rk_scan.cpp) | Book Running-Key scan: Edgar Allan Poe, U.S. Constitution, KJV Bible, Sherlock Holmes (`8.30M` offsets × 7 modes = **`58.1M` checks**, fwd & rev; corpus SHA-256 `3f98a9d9...`). *(Note: Howard Carter Tutankhamun Internet Archive URLs returned HTTP 401/503 — logged open, never treated as negative evidence.)* | Exact crib-char match | **0 hits (`>=10/24`)** |
| **Wave 5** | [`k4_wave5_quag4_affine_transp_autokey.cpp`](src/eliminations_v2/k4_wave5_quag4_affine_transp_autokey.cpp) | Periodic Affine (`P = 1..14`, `AZ` & `KA`); `51,604` Columnar (`W = 2..8`) & K3 matrix rotations × indicator-invariant (`d = 0..25`) CTAK (`L = 1..14`, both orders); Heuristic General Quagmire IV (`26! × 26!`) annealer (`P = 8, 11, 12, 13`) | Exact deterministic (Affine & Transp+CTAK); heuristic SA (Q4 control `err=0, qg=-5.522` — non-exhaustive!) | **0 exact Affine / Transp+CTAK hits**; Q4 SA produced `0` readable English hits (`qg ~ -6.0`, non-exhaustive) |
| **Wave 6** | [`k4_wave6_quag3_2sq_4sq_chao_irregular.cpp`](src/eliminations_v2/k4_wave6_quag3_2sq_4sq_chao_irregular.cpp) | Two-Square (H & V) & Four-Square (`130,403` KWs); Chaocipher (`900` Kryptos wheel pairs); Reflector Enigma (`K@73 → K` fixed point impossible); Heuristic Quagmire III (`26!`) annealer (`P = 8, 11, 12, 13`) | Exact deterministic (2Sq/4Sq/Chao/Enigma); heuristic SA (Q3 control `err=1` — non-exhaustive!) | **0 hits** |
| **Wave 6 Exact** | [`k4_quag12_p13_p16_exact.cpp`](src/eliminations_v2/k4_quag12_p13_p16_exact.cpp) | **Exact arbitrary-`26!` (`4×10²⁶` alphabets) Quagmire I (`Ac = AZ`) proof (`P = 2..25`)** & **Quagmire II (`Ap = AZ`) at `P = 13`**: exact union-find + full key-space enumeration | **100% Exact Algebraic Proof** | **Q1 algebraically impossible** for `P ∈ {2..12, 14, 15, 17, 18, 20, 21, 22, 25}`; exhaustively eliminated by IC for `P=13` (`5/26` inj, max `IC = 0.03737`) & `P=16` (`26,250/456,976` inj, max `IC = 0.04983`); **Q2 `P=13`: `0/676` injective (impossible!)** |
| **Final Checks** | [`k4_final_checks.cpp`](src/eliminations_v2/k4_final_checks.cpp) | Plain Vig/Beau + linear slope (`a = 0..25, P = 1..25`); `P = 21` on `(C_i - i) % 26` algebraically impossible for arbitrary-`26!` Q1; Exact Q1 `P = 18` (`0/11,881,376` inj) & `P = 20` (`0/26` inj) | **100% Exact Algebraic Proof** | **0 hits** |

> **Honesty Caveat on Heuristic Annealers (Waves 5–6 Q3/Q4):** Only the exact union-find/exhaustive sweeps are mathematical impossibilities across `26!`. The simulated-annealing sweeps for arbitrary-`26!` Quagmire III and Quagmire IV (`P = 8, 11, 12, 13`) are heuristic probes (the Q3 synthetic control plateaued at `err = 1`, and Q4 at `qg = -5.522`), so unrestricted `26!`-alphabet Q3/Q4 at open periods remain non-exhaustively probed rather than algebraically disproved.

---

## 3. Reproducing Waves 1–6

`evidence/quadgrams.bin.gz` (154 KB, decompressed SHA-256 `1bb6d62bd5905cb83f3ab1c3ee06debb70c8c65987f2fc75036d231243ef20a6`, trained on 3.94M letters of public-domain English prose: Sherlock Holmes, War & Peace, Moby Dick) and `evidence/kw_alphabets.txt.gz` are bundled directly in this repository.

```bash
# Fast verification (~5s: SHA-256 checks + zero-warning compile of all 12 C++20 sources + exact 26! proofs & sequence test):
./scripts/reproduce_eliminations_v2.sh --fast

# Full verification (~90s: all 11 standalone Wave 1-6 binaries verified against reports/eliminations_v2/):
./scripts/reproduce_eliminations_v2.sh
```

To run `k4_rk_scan` against your own local text corpus (e.g., Howard Carter's *The Tomb of Tut-Ankh-Amen*):

```bash
g++ -std=c++20 -O3 src/eliminations_v2/k4_rk_scan.cpp -o /tmp/k4_rk_scan
/tmp/k4_rk_scan /path/to/your_book_corpus.txt
```

---

## 4. Surviving Open Space

Any genuine Kryptos K4 encryption system sits outside all deterministic families eliminated above — most plausibly:
1. An **undocumented hand-drawn Ed Scheidt masking chart or physical grille** applied alongside a classical step.
2. A **running key from a private or unretrieved text** (such as Sanborn's notebooks or editions of Howard Carter's *Tomb of Tut-Ankh-Amen* that returned HTTP 401/503 on Internet Archive).
3. An **irregular or stateful multi-stage hand system**, or non-dictionary compound transposition paired with non-periodic substitution.
