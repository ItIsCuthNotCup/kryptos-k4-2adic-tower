# What Could Actually Crack Kryptos K4? — A Primary-Source Creator & Art-Practice Study

> **Scope Notice:** Kryptos K4 remains **publicly unbroken** (`UNK-001`, verified Dec 29, 2026). Scrambled plaintext strips found by Jarett Kobek & Richard Byrne in the Smithsonian Archives of American Art (Sept 2025) were sealed until 2075 without revealing the cipher method, and Paradigm bought Sanborn's private archive for `$962,500` (Nov 2025; disclosed June 2026) and created a paid SHA-256/KMS HMAC verifier without viewing the plaintext. Neither the encryption method nor the key has been recovered.

---

## 1. Studying the Creators: How Jim Sanborn & Ed Scheidt Actually Worked

Most K4 attacks fail because they treat K4 as a software-designed cryptogram instead of a **tactile, pencil-and-graph-paper sculpture built in 1988–1990 by a visual artist mentored by a retired CIA Cryptographic Center chairman**. Reviewing primary archival evidence changes what looks plausible:

### A. Jim Sanborn's Physical Working Process (Primary Sources)
1. **31-Column Taped Computation-Pad Scrolls (`kryptosbot.com/encoding-chart/`, Nov 2010 NYT / Dec 2026 forensic cell-by-cell audit):**
   - Sanborn enciphered K1 & K2 by hand on green 31-column engineering/computation pads taped page-to-page so they folded like an accordion scroll, writing 4-row blocks: *Plaintext / Key / Ciphertext / Blank*.
   - He enciphered K1–K4 during a four-day road trip trucking the petrified tree from Arizona — **strictly pencil, paper, and charts** (*"There are other ways to make codes rather than using algorithms, the bane of my existence"*).
   - Human transcription errors occurred at **two distinct stages**: on the worksheet (`PALIMPCEST` at pos 56 → `IQLUSION`) and during metal transfer (`E→R` → `UNDERGRUUND`, plus an omitted `S` in K2 turning `WESTXLAYERTWO` into `WESTIDBYROWS`).
2. **Sanborn's Direct 2005 CNN Recipe for Matrix + Tableau Combination (`elonka.com/x/2005CNN.html`):**
   - Pointing directly at *Antipodes*, Sanborn stated verbatim:
     > *"Now matrix codes are a very specific type of encoding system, in which you basically take a piece of paper, and you write a line of plain text out, right, in successive rows. And then basically you write it going from top to bottom instead of left to right... **And sometimes I used double matrixes and triple matrixes in order to develop a complicated system, and then went back to this table (pointing at Vigenère) to do the ultimate.**"*
   - In Wired (Jan 20, 2005), he added: *"It's also well-known that I did use some matrix codes Ed gave me, and **I have also designed visual systems for encoding**, which are much harder for cryptographers to crack because they're individualistic... I'd be modifying systems and developing my own, which would make it virtually impossible for [Scheidt] to decipher all of it."*
3. **Other Sanborn Cryptographic & Physical Artworks (Smithsonian Archives of American Art, `kryptosbot.com/archive/`, March 2026):**
   - ***Cyrillic Projector* (1992/1997, UNC Charlotte — solved Sept 2003):** A 5-ft bronze **cylinder** with light projected through perforated Cyrillic letters. Archival worksheets (`IMG_1202`, `IMG_1211`) show identical 3-row graph-paper encipherment (`Plaintext / Keyword МЕДУЗА or ФЧШЖИ / Ciphertext`) on a 32-letter `ТЕЊ` ("shadow") keyed Vigenère tableau.
   - ***Antipodes* (1997, Hirshhorn) & *Secret Past* (1992, Nancy Drysdale Gallery `IMG_1485`):** Duplicates the Kryptos text with only two English-side differences (`UNDERGROUND` corrected from `UNDERGRUUND`, and the **extra `L` on Row `N`** of the tableau omitted). Yet Sanborn told CNN in front of *Antipodes*: *"all the letters are here... It's possible that you could crack the whole thing from here."*
   - **Mirror-Reversed Metal & Light Projections (`IMG_1223`, `IMG_1543`, `IMG_1152`):** The Kryptos copper tableau itself is cut **mirror-reversed**; Sanborn's July 1994 waterjet invoice (`IMG_1543`) explicitly specifies `TEXT TO BE MIRROR IMAGE WORDS` (`FUMEE` mirrored); *King Street Gateway* (`IMG_1152`) projects sunlight through perforated copper onto plaza paving.
   - **Handwritten Cipher & Concealment Notes (`IMG_1569`, `IMG_1570`, `IMG_1571`, `IMG_1236`, `IMG_1555`, `IMG_1221`, `IMG_1428`, `IMG_1518`, `IMG_1531`):**
     - `IMG_1569`: Sanborn's own handwritten list: **`Beaufort cipher, Compass cipher, Morse code, Alphabet code`** + **`Cryptonyms`**.
     - `IMG_1570–1571`: CIA tradecraft glossary (`KUBARK`, `Blue Stripe Access`, `Flutter`, `OSS`, `MI5`, `Codes in the Shadows`, `Smoke and Mirrors`, `Secrecy: store house of the magic wands`, `Frequency Tables forming`).
     - `IMG_1236` & `IMG_1555`: *"encrypted message is included within set of modern day font characters. Could be done to shade an area"* and a sketch of **two stacked angled sheets labeled `Code Breaker` and `Coded`** (physical overlay / grille concept).
     - `IMG_1518` & `IMG_1428`: Three compass roses with needles pointing **WSW–ENE** (`EASTNORTHEAST`), plus a **Junction Buoy** bifurcation study (`CAN ODD#` black/green vs. `NUN EVEN#` red/red).
     - `IMG_1531` *(Anomaly)*: Punctuation stencil showing a **pencil-drawn `J` overlaid on `?`** (noting Ed Scheidt told Wired in Jan 2005: *"I think there are 98 characters left"*).
     - `IMG_1580` / `IMG_1582`: Notebook pages titled **`Copper "Veil"`** containing urgent covert-extraction phrases (and echoing Bob Woodward's 1987 CIA exposé *Veil*, contemporary with Sanborn's 1988–89 CIA research!).

### B. Ed Scheidt's Exact Clues (Wired Jan 21, 2005 & NPR June 9, 2005)
- *"There are four different processes. Two of them are similar and the other two are different things."*
- *"The techniques of the first three parts... used frequency counting... because the English language is still visible through the code. (But with) this other technique (in the fourth part), **I disguise that. So ... you need to solve the technique first and then go for the puzzle.**"*
- *"The masking technique may not be known."*
- *"I think there are 98 characters left."*

---

## 2. What Waves 17 & 18 Tested Immediately From These Creator Clues

Every immediately computable hypothesis emerging from the primary sources above was implemented as zero-warning C++20/OpenMP engines with passing M10 blind synthetic positive controls (`10/10` PASS):

- **Wave 17A (Flipped/Mirrored/Extra-`L` Copper Tableau & Compass Walks):** All 8 `D4` physical flips of the exact `26×30/31` carved copper tableau (with Row `N`'s extra `L`) + 24 compass-bearing walks (`6,864` configs) → **`0` non-trivial / English hits**.
- **Wave 17B (Exact `26!` `S(P) ± K_{i%P} + d*i` Linear & Quadratic Drift):** Directly tests `kryptosbot`'s Lean-verified `C_i + i (mod 2)` (`13/13`) & our `(C_i + 7i) mod 2^k` 2-adic tower (`26,728` exact `26!` drift models) → **`0` Q2 (`S(P)`-first) solutions for `P <= 11`, `0` high-IC for `P <= 16`, `0` quadratic `P <= 9`**.
- **Wave 17C (Exact `GF(2) × GF(13)` Two-Key Additive Poly `K1[i%P1] ± K2[i%P2]`):** Exact linear algebra mod 26 across all `71` pairs `P1+P2 <= 21` on `AZ`/`KA` (`426` families) plus `13` coprime pairs (including `(3,7)=21` `YAR × KRYPTOS`, `(7,10)=70`, `(8,10)=40`) across all `130,403` keyword alphabets (`5,085,717` families, **`> 10³¹` keys**) → **`0` consistent**.
- **Wave 17D (Sanborn's Literal 2005 CNN Recipe — Single + Double + Triple K3-Style Matrices + `IMG_1531` 98-char `?→J`):** `24,217` unique single/double/triple K3-style matrix permutations (ragged 97 + padded `98=7×14, 99=9×11, 100=10×10/4×25/5×20, 102=6×17, 104=8×13, 105=5×21/7×15`) × both orders × `AZ`/`KA`/Autokey/Exact `26!`, plus `2,306,304` 98-char `?→A..Z` `7×14`/`14×7` checks → **`0` hits**.
- **Wave 17E (K2-Style Human-Error Phase-Slip `Δ ∈ [-4..+4]` & `<= 2` Crib Typos):** Periodic `P=2..14`, Base-10 Gromark (`3,000,000`), and Autokey (`L=1..14`) allowing `1–4` omitted/inserted characters between cribs AND `<= 2` transcription typos (`>=22/24`) → **`0` hits**.
- **Wave 18A (Junction-Buoy Odd/Even Bifurcation & Binary-Mask Alternating Tableaux):** Independent even/odd streams (`P<=7` & exact `26!` `P<=5`), all `2,036` binary masks `M=2..10` × `6` tableau pairs × `P=1..12` (`145,872`), and 5 CT-state triggers → **`0` hits**.
- **Wave 18B (Paper Folds, Accordions, Riffles, & *Cyrillic Projector* Cylindrical Helices):** `3,156` unique fold/accordion/crease/helical-shear (`W=4..31`) permutations × both orders × `AZ`/`KA`/Exact `26!` → **`0` hits**.
- **Wave 18C (Ed Scheidt Masking — CRT `Z_2 × Z_13` Channels, `2×13` Split-Half Slides, & Exact `26!` General Multi-Tap Gromark):** `61,029,852` CRT/`2×13` tests across `130,405` alphabets (`0` mod-13 consistent); **`8,000,000 × 26!`** Base-10 general 2-tap (`±`, all 20 tap pairs `1<=a<b<=5`) Gromark (`0` consistent); **`1,116,248 × 26!`** general-base (`B ∈ {5,7,8,12,13,16,26}`) Gromark (`0` consistent).
- **Wave 18D (Sanborn Archive Running Keys × Exact `26!`):** `20,056 × 26!` alignments against `K0` Morse, *Cyrillic Projector* English text, `IMG_1580/1582` *Copper Veil*, `IMG_1566–1574` archive notes, and K2 coordinate strings → **`0` consistent**.

---

## 3. Six Concrete Things That Could Still Realistically Crack K4

After **18 M10-controlled cryptanalytic waves** spanning `> 10³⁵` effective keys, any remaining path that could genuinely crack K4 must sit outside uniform textbook/single-route classical ciphers AND remain hand-executable by a sculptor in 1989:

1. **A Keyed Double Transposition (`W1, W2 >= 7`) or Disrupted/Triangular Transposition (VIC-Style) Composed With `KA` Substitution:**
   - Wave 8 exhausted double columnar only through `W <= 6`, and Wave 17D exhausted *unkeyed* single/double/triple K3-style rectangular rotations. Two **keyed** columnar transpositions of lengths `7..14` (e.g., `KRYPTOS`, `PALIMPSEST`, `ABSCISSA`, `WELTZEITUHR`, `ALEXANDERPLATZ`, or Berlin/Egypt keywords — keyspace `~10¹⁶–10²²`) or a **VIC-style disrupted/incomplete transposition** + `KA` Vigenère/Beaufort is 100% hand-executable on green computation paper and completely untouched by generic statistical filters.
2. **A Non-Periodic / Bespoke Physical Overlay or Irregular Null-Removal Mask (`IMG_1236`, `IMG_1555`, `IMG_1221`):**
   - Sanborn's own archive shows stacked `Code Breaker`/`Coded` overlay sketches, an amber map-grid transparency over a `KA` tableau, and notes about hiding a message inside a larger font field *"to shade an area."* If 12–24 letters of K4 are irregular nulls positioned by a **custom hand-cut stencil/grille** (or a physical sculpture shadow/alignment mask) before/after a short substitution, fixed-period null shifts (Wave 7A) miss it — recovering the physical stencil pattern (or testing structured 73–85-char subsets constrained by the 24 crib slots) is a high-leverage open frontier.
3. **An Unacquired 1986–1989 Copyrighted or Private Running-Key Source Text:**
   - Waves 4B, 10A, 15, and 18D eliminated `7.91M` letters of public-domain Egypt/Carter/Berlin/espionage/Sanborn texts (`3.29B+` checks). Yet Sanborn's Smithsonian tradecraft notes (`IMG_1570–1571`, `IMG_1580`) contain exact 1980s CIA book vocabulary (`KUBARK`, `Blue Stripe Access`, `Flutter`, `store house of the magic wands`, `Copper "Veil"`). Acquiring and scanning specific **1980s nonfiction CIA books** (e.g., Bob Woodward *Veil* [1987], James Bamford *The Puzzle Palace* [1982], Ronald Kessler *Inside the CIA*, David Wise) plus **November 1989 *Washington Post* / *NYT* Berlin Wall reports** and **1986 Egypt travel guides** against our existing `k4_wave10a` OCR-tolerant engine remains one of the highest-probability realistic break paths.
4. **A Non-Periodic, Alternating-Parity Keystream `S(P_i) + k_i` (Explaining `C_i + i mod 2` [13/13] & `(C_i + 7i) mod 2^k`):**
   - `kryptosbot.com/crib-parity/` (Dec 2026) proved in Lean that `Substitute S(P) FIRST, THEN Shift by k_i` with `parity(k_i + i) = const` produces 13/13 crib parity automatically. Wave 17B eliminated periodic+linear drift `K_{i%P} + d*i` (`P <= 11`), and Wave 18C-1 eliminated periodic CRT `Z_2 × Z_13` (`P <= 9/12`), leaving open a **non-periodic alternating-parity keystream** (such as a checkerboard/compass-walk step on a 26-letter strip where every step is odd, or an irregular key schedule where parity alternates like `CAN ODD# / NUN EVEN#`) — or a rare statistical coincidence (`~1/100–1/200` for `mod 2`; `7×10⁻⁶` for the full `mod 2^k` tower).
5. **A Multi-Stage Hand Cipher With Cascading Transcription Error (Sanborn Typo in Layer 1 Feeding Layer 2):**
   - Wave 17E ruled out `<= 2` typos + phase-slips (`Δ ∈ [-4..+4]`) on *single-layer* periodic, autokey, and base-10 Gromark. However, in a **two-layer** scheme (e.g., Substitution → Transposition, or Double Transposition → Substitution), a single omitted letter or single-cell error in Layer 1 scatters across Layer 2, breaking exact 24/24 crib matching.
6. **Provenance & Archival Discovery (Unsealed Smithsonian Folders, Gallery Catalogs, & Paradigm's Verifier):**
   - Because 97 characters with an artist-customized hand method easily exceeds the Shannon unicity distance for blind search, the single highest-leverage non-brute-force breakthrough path is **archival forensics**: inspecting the remaining open Smithsonian Archives of American Art folders (Box 16 and Sanborn's *Covert Obsolescence* / *Code Room* / *Listening Post* / *Secret Past* studio catalogs) to identify Sanborn's exact visual system or 1986/1989 reference book — and validating any resulting full 97-character candidate objectively against Paradigm's KMS HMAC verifier.
