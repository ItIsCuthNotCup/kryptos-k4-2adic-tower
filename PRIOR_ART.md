# Prior-Art Audit: CIA Kryptos K4 2-Adic Modular Tower & Voynich 2026 Companion Check

**Audit Timestamp:** 29 December 2026 (UTC)  
**Originality Classification:** **`NOVELTY_UNVERIFIED`** (`numerical_originality_probability: null`)  
**Summary:** Live open-web searches as of 29 December 2026 found prior public documentation of K4's cyclic mod-26 crib distance sum (`47`) and base mod-2 crib-parity layer `(C_i + i) mod 2`, with zero open-web hits for the extended `(C_i + 7i) mod 2^k` (`k = 2..6`) 2-adic tower or the 73-character blind holdout. Because closed Kryptos mailing-list archives, private forums, and Paradigm's private Sanborn archive remain unread (`UNK-002`) and external scholarly peer review has not yet been conducted (`UNK-003`), originality is strictly capped at **`NOVELTY_UNVERIFIED`**.

---

## 1. Documented Prior Art Explicitly Credited

### 1.1 Kryptos K4 Primary & Cryptanalytic Literature
1. **Jim Sanborn & Edward Scheidt (1990; Official Cribs 2010, 2014, 2020):** Original 97-character K4 carving on the *Kryptos* sculpture at CIA Headquarters (`CIA_KRYPTOS_SCULPTURE_1990`, `EVID-001`) and public confirmation of `BERLIN` (2010), `CLOCK` (2014), and `EASTNORTHEAST` (2020).
2. **Richard Bean (*HistoCrypt* 2021; Nov 2024 Autoclave Slides):** *"Cryptodiagnosis of Kryptos K4"* (`https://ecp.ep.liu.se/index.php/histocrypt/article/view/157`). Documented K4's low cyclic mod-26 crib-pair distance sum (`47` across 13 equal-plaintext crib pairs — independently reproduced verbatim in `reports/controls_and_segments_output.txt`) and periodic/non-periodic diagnostics.
3. **Colin Patrick / KryptosBot (Oct/Dec 2026; updated Dec 25, 2026):** *"Odd and Even in the K4 Cribs"* (`https://www.kryptosbot.com/crib-parity/`, Dec 10, 2026) and public elimination dashboard (`https://www.kryptosbot.com/`). Formalized the base mod-2 crib-parity alignment `(C_i + i) mod 2` (`13/13` equal-letter pairs, Lean-verified, 1-in-205 after look-elsewhere) and published `53.1B+` classical cipher eliminations. Our 2-adic tower `(C_i + 7i) mod 2^k` (`k = 1..6`) explicitly extends Patrick's base `k = 1` layer.
4. **Jarett Kobek, Richard Byrne, RR Auction & Paradigm (2025–2026):** Kobek and Byrne located Sanborn's K4 plaintext notes in the Smithsonian Archives of American Art in September 2025 (keeping the plaintext unpublished); Sanborn's auctioned K4 archive sold via RR Auction on 20 November 2025 for `$962,500` to Paradigm (disclosed 12 June 2026; SHA-256 + Cloud KMS HMAC `$1` public verifier; Paradigm stated it had not read the plaintext and the encryption method remains publicly uncracked). This serves as the second independent root (`SMITHSONIAN_RR_AUCTION_2025_2026`) in our ACH matrix confirming a genuine plaintext exists without disclosing the algorithm.
5. **Recent Public K4 Notes (Nov–Dec 2026):** Checked `alexisrondeau.me/k4/` (Nov 2026) and `equalmuse` (`zenn.dev`, Dec 23, 2026, noting a within-crib shift spacing that failed `1/5` across cribs; our controls confirm the apparent `EASTNORTHEAST` vs `BERLINCLOCK` shift offset is a letter-set composition effect).

### 1.2 Voynich Manuscript 2026 Companion Literature
1. **Colin Layfield & Lisa Fagin Davis (*Digital Medievalist* 19, 10 July 2026):** *"Singulion Structure and the Voynich Manuscript"* (`https://journals.openedition.org/digitalmedievalist/2331`), proposing via Latent Semantic Analysis (LSA) that Voynich bifolia were composed as standalone 4-page "singulions" before nested binding.
2. **Nick Pelling (*Cipher Mysteries*, 6 December 2026):** *"Did Davis and Layfield's singulion analysis accidentally prove the Voynich is enciphered?"* (`https://ciphermysteries.com/2026/12/06/did-davis-and-layfields-singulion-analysis-accidentally-prove-the-voynich-is-enciphered`), asserting that no consistent `interior > exterior` decay existed and that confoliate similarity scored worse than both ("BSAAFU"). Our reproducible `ZL3b` audit (`src/voynich_singulion_check.py`) documents Herbal Q1–7's cross-scribe/Currier A↔B confounding (`16/47`; `16/46` excl. `f1`) and directly refutes Pelling's factual premises in homogeneous quires Q13 (`n=4`) and Q20 (`n=5`, `n=4`).

---

## 2. Open-Web Search Vectors Audited (29 December 2026)

| Prior-Art Vector | Query / Scope Checked | Status | Observed Result |
| :--- | :--- | :--- | :--- |
| **Original Publication Records** | K4 ciphertext, Sanborn 2010/2014/2020 crib releases, Bean *HistoCrypt* 2021 PDF & Nov 2024 slides | `complete` | Canonical ciphertext, 24 cribs, and Bean sum `47` verified. |
| **Active K4 Research Hubs** | `kryptosbot.com` (updated Dec 25, 2026), `kryptosbot.com/crib-parity/` (Dec 10, 2026), `alexisrondeau.me/k4/` (Nov 2026), `equalmuse/zenn.dev` (Dec 23, 2026) | `searched_no_hit` (for `k=2..6`) | Base mod-2 parity documented by Patrick (2026); `0` hits for `(C_i + 7i) mod 2^k` (`k=2..6`) or blind 73-char holdout. |
| **Scholarly & Code Repositories** | Google, GitHub, *HistoCrypt* proceedings, public K4 repos queried for `"2-adic"`, `"mod 16"`, `"mod 8"`, `"7i"`, `"C_i + 7i"` with Kryptos K4 | `searched_no_hit` | `0` open-web hits for the 2-adic modular tower or blind 73-character excess holdout. |
| **Alternative Terminology** | `"crib parity"`, `"mod 4"`, `"mod 8"`, `"mod 16"`, `"7*i"`, `"C + 7i"`, `"sawtooth"` with Kryptos K4 | `searched_no_hit` | `0` open-web hits beyond mod-2 parity. |
| **Closed Community Archives** | Historical Kryptos Yahoo Groups archive, Groups.io threads, private Discord servers | `partial` / **inaccessible** | **NOT queried** (not publicly indexed; material gap `UNK-002`). |
| **Paradigm Private Archive** | Paradigm's purchased Sanborn archive (`$962,500`, Nov 2025) and paid `$1` KMS HMAC verifier | `paywalled` / **inaccessible** | **NOT queried** (proprietary/private; material gap `UNK-002`). |

---

## 3. Material Research Gaps Enforcing `NOVELTY_UNVERIFIED`

Absence of open-web hits is **never** equated with proof of global historical priority:
1. **`UNK-002` (Closed Community & Private Archives):** Unindexed historical Kryptos mailing lists (Yahoo Groups / Groups.io), private Discord servers, unpublished personal notebooks, and Paradigm's private Sanborn archive (`$962,500`, Nov 2025) were not inspected. A private researcher could have noticed mod-4, mod-8, or mod-16 alignment prior to 29 December 2026.
2. **`UNK-003` (Pending External Scholarly Review):** All C++20/Python certifications, `uncover` v4.0.0 Blood gates, Challenger probes, and M16 `Id: NULL` read-only peer-verifier audits are internal verification steps (`independent_external_verification = false`), not external journal peer review.
3. **Source-Independence Discipline:** In `audits/publication_manifest.json`, both Bean (2021) and Patrick (2026) are marked `derived_from: ["CIA_KRYPTOS_SCULPTURE_1990"]` and `counted_as_independent_corroboration: false` so prior analyses of the same ciphertext never inflate the independent root-source count (`2`).
