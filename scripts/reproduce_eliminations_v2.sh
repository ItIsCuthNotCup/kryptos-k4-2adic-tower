#!/usr/bin/env bash
# Reproducibility verification harness for Waves 1-6 Eliminations (v2 Addendum):
#   ItIsCuthNotCup/kryptos-k4-2adic-tower
#
# Usage:
#   ./scripts/reproduce_eliminations_v2.sh --fast   # SHA-256 + zero-warning compile of all 12 C++20 sources + exact 26! proofs (~5s)
#   ./scripts/reproduce_eliminations_v2.sh          # Full reproduction of all 11 standalone binaries (~90s)

set -euo pipefail

FAST_MODE=0
for arg in "$@"; do
  case "$arg" in
    --fast) FAST_MODE=1 ;;
    -h|--help)
      echo "Usage: $0 [--fast]"
      exit 0
      ;;
    *)
      echo "Error: unknown argument '$arg' (use --fast or --help)" >&2
      exit 2
      ;;
  esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

TMPDIR_WORK="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_WORK"' EXIT

echo "============================================================================"
echo "KRYPTOS K4 WAVES 1-6 ELIMINATIONS (v2): VERIFICATION HARNESS"
echo "Repo root : $REPO_ROOT"
echo "Mode      : $([ "$FAST_MODE" -eq 1 ] && echo "FAST (compile all 12 + exact 26! algebraic proofs & seq-order test)" || echo "FULL (all 11 standalone Wave 1-6 binaries)")"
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

echo "[2/3] Compiling all 12 v2 C++20 sources with -std=c++20 -O3 -Wall -Wextra -Werror..."
for f in "$REPO_ROOT"/src/eliminations_v2/*.cpp; do
  name="$(basename "$f" .cpp)"
  g++ -std=c++20 -O3 -Wall -Wextra -Werror "$f" -o "$TMPDIR_WORK/$name"
done
echo "  PASS: All 12 C++20 sources compiled cleanly with zero warnings."

echo "[3/3] Executing deterministic verification diffs against reports/eliminations_v2/..."
"$TMPDIR_WORK/k4_quag12_p13_p16_exact" > "$TMPDIR_WORK/k4_quag12_p13_p16_exact.txt"
diff -u "$REPO_ROOT/reports/eliminations_v2/k4_quag12_p13_p16_exact.txt" "$TMPDIR_WORK/k4_quag12_p13_p16_exact.txt"
echo "  PASS: k4_quag12_p13_p16_exact.txt reproduced byte-for-byte."

"$TMPDIR_WORK/k4_final_checks" "$TMPDIR_WORK/quadgrams.bin" > "$TMPDIR_WORK/k4_final_checks.txt"
diff -u "$REPO_ROOT/reports/eliminations_v2/k4_final_checks.txt" "$TMPDIR_WORK/k4_final_checks.txt"
echo "  PASS: k4_final_checks.txt reproduced byte-for-byte."

"$TMPDIR_WORK/k4_seq_order_test" "$TMPDIR_WORK/quadgrams.bin" > "$TMPDIR_WORK/k4_seq_order_test.txt"
diff -u "$REPO_ROOT/reports/eliminations_v2/k4_seq_order_test.txt" "$TMPDIR_WORK/k4_seq_order_test.txt"
echo "  PASS: k4_seq_order_test.txt reproduced byte-for-byte."

if [[ "$FAST_MODE" -eq 0 ]]; then
  "$TMPDIR_WORK/k4_wave1a_autokey_all_d" "$TMPDIR_WORK/quadgrams.bin" "$TMPDIR_WORK/kw_alphabets.txt" > "$TMPDIR_WORK/k4_wave1a_autokey_all_d.txt"
  diff -u "$REPO_ROOT/reports/eliminations_v2/k4_wave1a_autokey_all_d.txt" "$TMPDIR_WORK/k4_wave1a_autokey_all_d.txt"
  echo "  PASS: k4_wave1a_autokey_all_d.txt reproduced byte-for-byte."

  "$TMPDIR_WORK/k4_wave1b_2adic_keys" "$TMPDIR_WORK/quadgrams.bin" > "$TMPDIR_WORK/k4_wave1b_2adic_keys.txt"
  diff -u "$REPO_ROOT/reports/eliminations_v2/k4_wave1b_2adic_keys.txt" "$TMPDIR_WORK/k4_wave1b_2adic_keys.txt"
  echo "  PASS: k4_wave1b_2adic_keys.txt reproduced byte-for-byte."

  "$TMPDIR_WORK/k4_wave2_hill_rotor_transp_noncomm" "$TMPDIR_WORK/quadgrams.bin" > "$TMPDIR_WORK/k4_wave2_hill_rotor_transp_noncomm.txt"
  diff -u "$REPO_ROOT/reports/eliminations_v2/k4_wave2_hill_rotor_transp_noncomm.txt" "$TMPDIR_WORK/k4_wave2_hill_rotor_transp_noncomm.txt"
  echo "  PASS: k4_wave2_hill_rotor_transp_noncomm.txt reproduced byte-for-byte."

  "$TMPDIR_WORK/k4_wave3a_transp_running_poly" "$TMPDIR_WORK/quadgrams.bin" "$TMPDIR_WORK/kw_alphabets.txt" > "$TMPDIR_WORK/k4_wave3a_transp_running_poly.txt"
  diff -u "$REPO_ROOT/reports/eliminations_v2/k4_wave3a_transp_running_poly.txt" "$TMPDIR_WORK/k4_wave3a_transp_running_poly.txt"
  echo "  PASS: k4_wave3a_transp_running_poly.txt reproduced byte-for-byte."

  "$TMPDIR_WORK/k4_wave3b_2adic_direct_decode" "$TMPDIR_WORK/quadgrams.bin" > "$TMPDIR_WORK/k4_wave3b_2adic_direct_decode.txt"
  diff -u "$REPO_ROOT/reports/eliminations_v2/k4_wave3b_2adic_direct_decode.txt" "$TMPDIR_WORK/k4_wave3b_2adic_direct_decode.txt"
  echo "  PASS: k4_wave3b_2adic_direct_decode.txt reproduced byte-for-byte."

  "$TMPDIR_WORK/k4_wave4a_triangle_poly_2layer_playfair" "$TMPDIR_WORK/quadgrams.bin" "$TMPDIR_WORK/kw_alphabets.txt" > "$TMPDIR_WORK/k4_wave4a_triangle_poly_2layer_playfair.txt"
  diff -u "$REPO_ROOT/reports/eliminations_v2/k4_wave4a_triangle_poly_2layer_playfair.txt" "$TMPDIR_WORK/k4_wave4a_triangle_poly_2layer_playfair.txt"
  echo "  PASS: k4_wave4a_triangle_poly_2layer_playfair.txt reproduced byte-for-byte."

  "$TMPDIR_WORK/k4_wave5_quag4_affine_transp_autokey" "$TMPDIR_WORK/quadgrams.bin" > "$TMPDIR_WORK/k4_wave5_quag4_affine_transp_autokey.txt"
  diff -u "$REPO_ROOT/reports/eliminations_v2/k4_wave5_quag4_affine_transp_autokey.txt" "$TMPDIR_WORK/k4_wave5_quag4_affine_transp_autokey.txt"
  echo "  PASS: k4_wave5_quag4_affine_transp_autokey.txt reproduced byte-for-byte."

  "$TMPDIR_WORK/k4_wave6_quag3_2sq_4sq_chao_irregular" "$TMPDIR_WORK/quadgrams.bin" "$TMPDIR_WORK/kw_alphabets.txt" > "$TMPDIR_WORK/k4_wave6_quag3_2sq_4sq_chao_irregular.txt"
  diff -u "$REPO_ROOT/reports/eliminations_v2/k4_wave6_quag3_2sq_4sq_chao_irregular.txt" "$TMPDIR_WORK/k4_wave6_quag3_2sq_4sq_chao_irregular.txt"
  echo "  PASS: k4_wave6_quag3_2sq_4sq_chao_irregular.txt reproduced byte-for-byte."
fi

echo "============================================================================"
echo "ALL KRYPTOS K4 v2 ELIMINATION CHECKS PASSED BYTE-FOR-BYTE"
echo "============================================================================"
