#!/usr/bin/env bash
# Reproducibility verification harness for Waves 7-18 Eliminations (v3 Addendum):
#   ItIsCuthNotCup/kryptos-k4-2adic-tower
#
# Usage:
#   ./scripts/reproduce_eliminations_v3.sh --fast                  # SHA-256 + zero-warning compile of all 12 C++20 sources + Waves 10B, 12, 13, 14, 16, 17, 18 (~20s)
#   ./scripts/reproduce_eliminations_v3.sh [--corpus-dir DIR]      # Full run of all 12 Wave 7-18 binaries (~70-90s)

set -euo pipefail

FAST_MODE=0
CORPUS_DIR=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --fast) FAST_MODE=1; shift ;;
    --corpus-dir) CORPUS_DIR="$2"; shift 2 ;;
    -h|--help)
      echo "Usage: $0 [--fast] [--corpus-dir DIR]"
      exit 0
      ;;
    *)
      echo "Error: unknown argument '$1'" >&2
      exit 2
      ;;
  esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

TMPDIR_WORK="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_WORK"' EXIT

echo "============================================================================"
echo "KRYPTOS K4 WAVES 7-18 ELIMINATIONS (v3): VERIFICATION HARNESS"
echo "Repo root : $REPO_ROOT"
echo "Mode      : $([ "$FAST_MODE" -eq 1 ] && echo "FAST (compile all 12 + deterministic Waves 10B, 12, 13, 14, 16, 17, 18)" || echo "FULL (all 12 Wave 7-18 engines)")"
echo "============================================================================"

echo "[1/3] Decompressing and verifying bundled quadgrams.bin & kw_alphabets.txt..."
gzip -dc "$REPO_ROOT/evidence/quadgrams.bin.gz" > "$TMPDIR_WORK/quadgrams.bin"
gzip -dc "$REPO_ROOT/evidence/kw_alphabets.txt.gz" > "$TMPDIR_WORK/kw_alphabets.txt"

check_sha() {
  local expected="$1"
  local file="$2"
  local actual
  actual="$(sha256sum "$file" | awk '{print $1}')"
  if [[ "$actual" != "$expected" ]]; then
    echo "FAIL: SHA-256 mismatch for $file (expected $expected, got $actual)" >&2
    exit 1
  fi
}

check_sha "1bb6d62bd5905cb83f3ab1c3ee06debb70c8c65987f2fc75036d231243ef20a6" "$TMPDIR_WORK/quadgrams.bin"
check_sha "35722b0c69fe7417335d1ae75d050798dac380275098cd9d239f666f3a8f0202" "$TMPDIR_WORK/kw_alphabets.txt"
echo "  PASS: Decompressed quadgrams.bin and kw_alphabets.txt SHA-256 digests verified."

echo "[2/3] Compiling all 12 v3 C++20 sources with -std=c++20 -O3 -fopenmp -Wall -Wextra -Werror..."
for f in "$REPO_ROOT"/src/eliminations_v3/*.cpp; do
  name="$(basename "$f" .cpp)"
  g++ -std=c++20 -O3 -fopenmp -Wall -Wextra -Werror "$f" -o "$TMPDIR_WORK/$name"
done
echo "  PASS: All 12 C++20 Wave 7-18 sources compiled cleanly with zero warnings."

echo "[3/3] Executing deterministic verification checks (M10 positive controls + K4 eliminations)..."
"$TMPDIR_WORK/k4_wave10b_cbc_autokey_integrated_stateful" "$TMPDIR_WORK/quadgrams.bin" > "$TMPDIR_WORK/k4_wave10b.txt"
diff -u "$REPO_ROOT/reports/eliminations_v3/k4_wave10b.txt" "$TMPDIR_WORK/k4_wave10b.txt"
echo "  PASS: k4_wave10b.txt reproduced byte-for-byte."

"$TMPDIR_WORK/k4_wave12_nonreflector_rotors_math_keys_transp_prog_cbc" "$TMPDIR_WORK/quadgrams.bin" > "$TMPDIR_WORK/k4_wave12.txt"
diff -u "$REPO_ROOT/reports/eliminations_v3/k4_wave12.txt" "$TMPDIR_WORK/k4_wave12.txt"
echo "  PASS: k4_wave12.txt reproduced byte-for-byte."

"$TMPDIR_WORK/k4_wave13_q4_26fact_sculpture_chao_portax_2x13bifid" "$TMPDIR_WORK/kw_alphabets.txt" > "$TMPDIR_WORK/k4_wave13.txt"
grep -q "M10 Control 13A.*PASS" "$TMPDIR_WORK/k4_wave13.txt"
grep -q "Q4-A high-IC(>0.060) hits=0" "$TMPDIR_WORK/k4_wave13.txt"
grep -q "poly_hits=0, exact26!_hits=0" "$TMPDIR_WORK/k4_wave13.txt"
grep -q "hits=0" "$TMPDIR_WORK/k4_wave13.txt"
echo "  PASS: k4_wave13 (Exact Semi-Arbitrary 26! Q4, 4x31 Sculpture Panel, Chaocipher, Portax, 2x13 Bifid, Double Autokey, 3-Stage MITM) verified."

"$TMPDIR_WORK/k4_wave14_weltzeituhr_berlinclock_compass_morse_masks" > "$TMPDIR_WORK/k4_wave14.txt"
diff -u "$REPO_ROOT/reports/eliminations_v3/k4_wave14.txt" "$TMPDIR_WORK/k4_wave14.txt"
echo "  PASS: k4_wave14.txt (Mengenlehreuhr, Weltzeituhr, 28x31 planes, compass, Morse, linear-stateful, mod-97 decimations) reproduced byte-for-byte."

"$TMPDIR_WORK/k4_wave16_slope_transp_and_k123_26fact" > "$TMPDIR_WORK/k4_wave16.txt"
diff -u "$REPO_ROOT/reports/eliminations_v3/k4_wave16.txt" "$TMPDIR_WORK/k4_wave16.txt"
echo "  PASS: k4_wave16.txt (2-adic slope x transp, Berlin-Clock chunk reversals, K1-K3 26! cross-panel) reproduced byte-for-byte."

"$TMPDIR_WORK/k4_wave17_sanborn_charts_matrices_and_phase_slips" "$TMPDIR_WORK/quadgrams.bin" "$TMPDIR_WORK/kw_alphabets.txt" > "$TMPDIR_WORK/k4_wave17.txt"
diff -u "$REPO_ROOT/reports/eliminations_v3/k4_wave17.txt" "$TMPDIR_WORK/k4_wave17.txt"
echo "  PASS: k4_wave17.txt (Sanborn flipped/extra-L charts, exact 26! drift, GF(2)xGF(13) two-key, 24k K3 matrices, phase-slips) reproduced byte-for-byte."

"$TMPDIR_WORK/k4_wave18_bifurcation_masking_grille_and_gromark_general" "$TMPDIR_WORK/quadgrams.bin" "$TMPDIR_WORK/kw_alphabets.txt" > "$TMPDIR_WORK/k4_wave18.txt"
diff -u "$REPO_ROOT/reports/eliminations_v3/k4_wave18.txt" "$TMPDIR_WORK/k4_wave18.txt"
echo "  PASS: k4_wave18.txt (Junction-buoy bifurcation, paper folds/helices, CRT Z2xZ13, 9.12M x 26! multi-tap Gromark, archive RK) reproduced byte-for-byte."

if [[ "$FAST_MODE" -eq 0 ]]; then
  "$TMPDIR_WORK/k4_wave7_nulls_interrupted_progressive" "$TMPDIR_WORK/quadgrams.bin" "$TMPDIR_WORK/kw_alphabets.txt" > "$TMPDIR_WORK/k4_wave7.txt"
  grep -q "M10 Control 7A.*PASS" "$TMPDIR_WORK/k4_wave7.txt"
  echo "  PASS: k4_wave7 verified."

  "$TMPDIR_WORK/k4_wave8_mitm_two_system_hybrids" "$TMPDIR_WORK/quadgrams.bin" "$TMPDIR_WORK/kw_alphabets.txt" > "$TMPDIR_WORK/k4_wave8.txt"
  grep -q "M10 Control 8A.*PASS" "$TMPDIR_WORK/k4_wave8.txt"
  grep -q "0 crib-consistent survivors" "$TMPDIR_WORK/k4_wave8.txt"
  echo "  PASS: k4_wave8 verified."

  "$TMPDIR_WORK/k4_wave9_gromark_lcg_xor_fractionation_machines" "$TMPDIR_WORK/quadgrams.bin" "$TMPDIR_WORK/kw_alphabets.txt" > "$TMPDIR_WORK/k4_wave9.txt"
  grep -q "M10 Control 9C-1.*PASS" "$TMPDIR_WORK/k4_wave9.txt"
  echo "  PASS: k4_wave9 verified."

  mkdir -p "$TMPDIR_WORK/empty_corpus"
  USE_CORPUS="${CORPUS_DIR:-$TMPDIR_WORK/empty_corpus}"
  "$TMPDIR_WORK/k4_wave10a_carter_and_corpus_rk" "$TMPDIR_WORK/quadgrams.bin" "$USE_CORPUS" > "$TMPDIR_WORK/k4_wave10a.txt"
  grep -q "M10 Control 10A.*PASS" "$TMPDIR_WORK/k4_wave10a.txt"
  echo "  PASS: k4_wave10a verified (corpus=$USE_CORPUS)."

  "$TMPDIR_WORK/k4_wave11_transp_26fact_ptak_trifid27_grille_berlin" "$TMPDIR_WORK/quadgrams.bin" "$TMPDIR_WORK/kw_alphabets.txt" > "$TMPDIR_WORK/k4_wave11.txt"
  grep -q "M10 Control 11A.*PASS" "$TMPDIR_WORK/k4_wave11.txt"
  echo "  PASS: k4_wave11 verified."
fi

echo "============================================================================"
echo "ALL WAVES 7-18 (v3) CHECKS PASSED!"
echo "============================================================================"
