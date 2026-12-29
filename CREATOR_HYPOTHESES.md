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

## 3. Six Concrete Candidates — Executed Strictly in Priority Order (Waves 19–23 + Archival Audit)

After Waves 1–18 (`> 10³⁵` effective keys), six realistic hand-executable & archival crack avenues remained. We executed **all six in strict priority order** with zero-warning C++20/OpenMP engines, passing M10 positive controls on every single wave (`15/15` new M10 controls PASS), and honest archival verification:

### Candidate #1 → **Wave 19 (`k4_wave19_double_col7_and_vic_disrupted.cpp`) — ELIMINATED (`0` hits, `4/4` M10 PASS)**
- **19A Unrestricted Double Columnar (`W=7`):** Exhausted ALL **`34,191,360`** pairs (`W7×W7 = 25,401,600` + `W7×W2..6 = 4,394,880` + `W2..6×W7 = 4,394,880`) × **all 3 orders** (`Sub→ColA→ColB`, forward `ColA→ColB→Sub`, and scatter `ColA⁻¹→ColB⁻¹→Sub`) × `AZ`/`KA` Vig/Beau/Var (`P<=12`/`P<=10`) → **`0` English hits**.
- **19B Domain-Keyword Double Columnar (`W=5..20`):** `197` curated Sanborn/Kryptos/Berlin/Egypt/CIA keys (`38,809` pairs) × 3 orders × `AZ`/`KA` (`P<=14`), Autokey (`L<=14`), Exact `26!` (`P<=10`) → **`0` hits**.
- **19C Authentic VIC-Style Disrupted (Triangular) Transposition & Double-VIC:** `11,990` unique single-VIC perms (exhaustive `W=5..7 × 2` variants + domain `W=8..20`) × 3 orders + **`705,600`** authentic Double-VIC pairs (`StdCol W=5..6 → Disrupted VIC W=5..6`) × both orders × `AZ`/`KA` (`P<=12`) → **`0` hits**.
- **Surviving sliver:** Unrestricted *non-domain* double columnar with `W1, W2 >= 8` (`(8!)² = 1.63×10⁹` pairs) or irregular/non-columnar custom transpositions.

### Candidate #2 → **Wave 20 (`k4_wave20_null_subsets_grilles_and_gromark_nulls.cpp`) — ELIMINATED (`0` hits, `2/2` M10 PASS)**
- **Structural Invariant Used:** Only `14` distinct ciphertext letters appear in K4's 24 crib slots; the remaining **12 letters (`A,B,C,D,E,H,I,J,O,U,W,X`) NEVER appear in any crib ciphertext slot**.
- **20A Exhaustive Non-Crib Null-Letter Subsets:** ALL **`2¹² - 1 = 4,095`** subsets of those 12 shading letters × `AZ`/`KA` (`P<=16`), Autokey (`L<=14`), Exact `26!` (`P<=10`), K3 rectangular rotations (all divisors of `N_clean`), & Columnar `W=2..6` (`872` perms for popcount `<=3`) → **`0` hits**.
- **20B Periodic Cardan Grilles (`M=2..31`):** ALL **`1,332`** unique crib-preserving periodic stencils × Poly/Autokey/Exact `26!`/Matrix rotations → **`0` hits**.
- **20C Arbitrary Inter-Crib Nulls × Gromark (`26!`) & Progressive:** ALL **`660`** arbitrary inter-crib null placements (`n1∈0..21, n2∈0..29`) × **`264,000,000 × 26!`** Base-10 Gromark + **`924,000`** Progressive keys (`P=1..14`) → **`0` hits**.
- **Surviving sliver:** Completely aperiodic, non-letter-keyed physical stencil/grille masks where null positions follow an unrecorded artist cutout (not a fixed letter set and not periodic `M<=31`).

### Candidate #3 → **Wave 21 (`k4_wave21_1986_1989_running_key.cpp`) — OPEN CORPUS ELIMINATED (`0` hits, `2/2` M10 PASS); COPYRIGHTED 1980s BOOKS REMAIN OPEN**
- **Primary Notebook Attribution Audit (`IMG_1570`, `IMG_1571`, `IMG_1580/1582`):**
  - `KUBARK` + `Flutter` (`LCFLUTTER`) are **directly verified** in the declassified CIA manual *KUBARK Counterintelligence Interrogation* (July 1963, scanned in Wave 21).
  - The 2-letter cryptonym digraph rule (`IMG_1570`), `"Top Secret = Blue Stripe Access"`, `"Polygraph = Flutter"`, and `"burst transmitters"` match standard 1975–1989 CIA nonfiction: Philip Agee *Inside the Company* (1975), James Bamford *The Puzzle Palace* (1982), John Ranelagh *The Agency* (1986), Bob Woodward *Veil* (1987), David Wise *The Spy Who Got Away* (1988), and Ronald Kessler *Spy vs. Spy* (1988) / *Moscow Station* (1989). All of these trade books are **borrow-only (HTTP 403)** on Internet Archive and were NOT bypassed.
  - Internet Archive full-text search returned `0` exact hits for `"store house of the magic wands"` / `"Codes in the Shadows"`, suggesting those phrases — along with `Copper "Veil"` on separate notebook pages `IMG_1580/1582` — may be Sanborn's own thematic notes rather than verbatim quotes.
- **Wave 21 Scan (`23` verified open HTTP 200 primary texts + `3` built-in anchors = `4,099,389` letters):** Nov 9–28, 1989 Berlin Wall transcripts (Schabowski press conf & *Zettel*, Willy Brandt, Helmut Kohl), declassified CIA Kryptos & 1963 `KUBARK` manuals, 1989–90 DCI William H. Webster speeches, *The Shadow #1*, and 9 additional Egypt/Tutankhamun texts (825 MB Bush 1989 GPO PDF timed out cleanly at 60s).
  - **`1,704,307,488`** OCR-tolerant `AZ`/`KA` checks (`ALL d=0..25`, fwd+rev): global best `10/24`, **`0` hits**.
  - **`65,550,288 × 26! × 26`** Exact Arbitrary-`26!` **Q2-RK** + **`65,550,288 × 26! × 26`** Exact **Q1-RK**: **`0` exact hits**!
- **Surviving sliver:** Licensed/physical copies of copyrighted 1980s CIA trade books (Woodward *Veil*, Wise, Kessler, Ranelagh, Bamford), Nov 1989 *Washington Post*/*NYT* Berlin coverage, or Sanborn's own unpublished private text.

### Candidate #4 → **Wave 22 (`k4_wave22_alternating_parity_and_2adic_streams.cpp`) — ELIMINATED (`0` hits, `3/3` M10 PASS)**
- **22A Autokey + Linear Drift `d*i`:** `4,600` configs (incl. `2,800 × 26!` CTAK+drift `L=1..14, d=1..25`) → **`0` hits**.
- **22B Exact `26!` Integrated Wheel-Stepping (`k_i = k_{i-1} + K[i%P]`):** `1,456` exact `26!` families covering **`> 10³⁸` keys** (`P=1..14`) via exact block-sum de-drift → **`0` hits**.
- **22C Alternating-Parity & 2-Adic Low-Bit Streams × Exact `26!`:** **`5,200,000 × 26!`** Integrated Odd-Step Gromark (`k_i = k_{i-1} + 2*g_i + a`, auto-producing `13/13` parity!), **`3,200,000 × 26!`** 2-Adic Low-Bit Perturbation (`b*i + 2^m*g_i, m=1..4`), & **`633,672 × 26!`** Checkerboard Odd-Step Walks (`2,031` binary/CT streams × `156` odd pairs) → **`0` consistent / `0` high-IC**.
- **22D Cubic Polynomials & Integer Recurrences × Exact `26!`:** ALL `17,576` cubics `a*i³+b*i²+c*i` × 4 modes + Fibonacci/Lucas/Pell/Tribonacci/Triangular/Prime sequences (`88,304 × 26!`) → **`0` consistent**.

### Candidate #5 → **Wave 23 (`k4_wave23_two_layer_typo_and_omit1_rescue.cpp`) — ELIMINATED (`0` hits, `4/4` M10 PASS)**
- **23A Typo-Tolerant (`<= 2` Errors, `>= 22/24`) 2-Layer `Transp × Poly`:** ALL **`46,509`** perms (Columnar `W=2..8` + single/double K3 matrices) × **all 3 orders** (`Sub→T`, forward `T→Sub`, scatter `T⁻¹→Sub`) × `AZ`/`KA` (`P=2..12`) → **`0` hits (`>= 22/24`)**.
- **23B Typo-Tolerant (`>= 22/24`) 2-Layer Keyed Quagmire:** `4,694,508` checks (`130,403` keyed alphabets × `AZ`/`KA` × Vig/Beau × `P=2..10`) → **`0` hits**.
- **23C 1 Omitted Copper Char (`98 → 97`, K2 Omitted-`S` Style) Inside `Sub → Transp`:** `888` perms (`7×14`, `14×7` dihedral + Columnar `W=2..6`) × `98` drop slots × `2` shifts = **`7,658,112`** checks → **`0` crib-consistent**.

### Candidate #6 → **Archival & Institutional Verification (Dec 29, 2026)**
- **Smithsonian Archives of American Art (`sova.si.edu`):** Verified currently returning a server-side HTTP 500/503 Cloudflare outage (logged honestly; not bypassed). Remaining open physical folders (Box 16 and Sanborn's *Covert Obsolescence* / *Code Room* / *Listening Post* / *Secret Past* gallery catalogs) require in-person archival reading once online finding aids return.
- **Paradigm Acquisition & Verifier (`paradigm.xyz/writing/kryptos`, announced June 12, 2026):** Confirmed `$962,500` archive purchase, blind AWS KMS/SHA-256 `$1` plaintext verifier (no Paradigm employee has read K4's plaintext), upcoming 97-character **K5** ciphertext release, and 10 Kryptos-style CTF puzzles (`$10,000` prize pool).

---

## 4. Bottom Line After 23 Waves

After **23 M10-controlled cryptanalytic waves** (`> 10³⁸` effective keys, `12.01M` running-key letters, `34.19M` double-columnar pairs, `918B` Wheatstone wheel pairs, exhaustive `4,095` non-crib null subsets, typo-tolerant 2-layer sweeps, and exact `26!` algebraic theorems), **K4 remains unbroken (`UNK-001`)**. What survives is now extraordinarily tight:
1. A **copyrighted/private running-key source** (1980s CIA trade book, Nov 1989 newspaper, or unpublished Sanborn text) not in our 12.01M-letter open corpus;
2. An **aperiodic, bespoke artist-designed visual/physical masking system** (non-letter-keyed cutout stencil or custom graph-paper rule exceeding Shannon unicity on 97 chars without archival recovery of the physical artifact); or
3. A **high-width (`W >= 8`) unrestricted double/irregular transposition** or **3-layer non-standard composition** outside single-pass classical families.

