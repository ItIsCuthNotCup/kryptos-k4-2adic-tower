#!/usr/bin/env bash
# One-command byte-for-byte reproducibility harness for:
#   ItIsCuthNotCup/kryptos-k4-2adic-tower
#
# Usage:
#   ./scripts/reproduce_all.sh          # Full byte-for-byte verification (~90s incl. 1M shuffles)
#   ./scripts/reproduce_all.sh --fast   # Fast deterministic check (~15s: hashes + build + controls + M10 sweeps)

set -euo pipefail

FAST_MODE=0
for arg in "$@"; do
  case "$arg" in
    --fast) FAST_MODE=1 ;;
    -h|--help)
      echo "Usage: $0 [--fast]"
      echo "  default : Verify SHA-256 digests, build C++20 (-Wall -Wextra -Werror), run Python controls,"
      echo "            M10 classical sweeps, and full 1,000,000-shuffle certification with byte-for-byte diffs."
      echo "  --fast  : Same as above, skipping only the ~77s 1,000,000-shuffle execution."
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
echo "KRYPTOS K4 2-ADIC TOWER: ONE-COMMAND BYTE-FOR-BYTE VERIFICATION"
echo "Repo root : $REPO_ROOT"
echo "Mode      : $([ "$FAST_MODE" -eq 1 ] && echo "FAST (skipping 1M-shuffle execution)" || echo "FULL (including 1,000,000-shuffle certification)")"
echo "============================================================================"

echo "[1/5] Verifying canonical M1 EVID-001..008 SHA-256 digests..."
check_sha() {
  local expected="$1"
  local file="$2"
  local actual
  actual="$(sha256sum "$file" | awk '{print $1}')"
  if [[ "$actual" != "$expected" ]]; then
    echo "FAIL: SHA-256 mismatch for $file" >&2
    echo "  expected: $expected" >&2
    echo "  actual  : $actual" >&2
    exit 1
  fi
}

check_sha "2797de1451ab97118211735dcef370fc5acd70829f164aa043c47cbf40f0a5a3" "$REPO_ROOT/evidence/k4_ciphertext.txt"
check_sha "d3039c52e86e1d35d9cbe76501fd2c1551ebb8eb29acd9c04b19ba4cee46ee4c" "$REPO_ROOT/src/k4_2adic_certify_v2.cpp"
check_sha "203494bfe596f29cf41a6ce0ba225f5e82d9292bd2220f50fbdeecfa995faa64" "$REPO_ROOT/reports/certify_v2_1M_output.txt"
check_sha "e78d3e6db7cd782da8614774af7b259503a2b4df1766986bf6cd30f05abf9f87" "$REPO_ROOT/src/k4_controls_and_segments.py"
check_sha "df52f829faa80ccff359121fa28f120056d7dc21ab9630df1956db4eb110e9b0" "$REPO_ROOT/reports/controls_and_segments_output.txt"
check_sha "d9207a792f3fffd9a1b8f346b7d4fbc962ce87a37d58caf1b7067cfb19a9c2d5" "$REPO_ROOT/src/k4_open_p22_and_m10.cpp"
check_sha "006b68121dec5429f4e4f6ca454e3e41903d040048b23aba3f2df516eabad616" "$REPO_ROOT/reports/open_p22_and_m10_output.txt"
check_sha "ef8136c76f825c3e339043d29dffc08316fcba71e645b8017d0724fe0e909610" "$REPO_ROOT/src/voynich_singulion_check.py"
check_sha "500f925d95fbce505bf04747e2da1e582fc93cee2c6ff8aa0d93c65426716fff" "$REPO_ROOT/reports/voynich_singulion_output.txt"

gzip -dc "$REPO_ROOT/evidence/kw_alphabets.txt.gz" > "$TMPDIR_WORK/kw_alphabets.txt"
check_sha "35722b0c69fe7417335d1ae75d050798dac380275098cd9d239f666f3a8f0202" "$TMPDIR_WORK/kw_alphabets.txt"
echo "  PASS: All 10 SHA-256 digests (including decompressed kw_alphabets.txt) match canonical M1 EVID hashes."

echo "[2/5] Compiling C++20 sources with -std=c++20 -O3 -Wall -Wextra -Werror..."
g++ -std=c++20 -O3 -Wall -Wextra -Werror "$REPO_ROOT/src/k4_2adic_certify_v2.cpp" -o "$TMPDIR_WORK/k4_2adic_certify_v2"
g++ -std=c++20 -O3 -Wall -Wextra -Werror "$REPO_ROOT/src/k4_open_p22_and_m10.cpp" -o "$TMPDIR_WORK/k4_open_p22_and_m10"
echo "  PASS: Zero compiler warnings on both C++20 binaries."

echo "[3/5] Running Python controls, segments & SYNTH A-E (byte-for-byte diff)..."
python3 -B "$REPO_ROOT/src/k4_controls_and_segments.py" > "$TMPDIR_WORK/controls_out.txt"
diff -u "$REPO_ROOT/reports/controls_and_segments_output.txt" "$TMPDIR_WORK/controls_out.txt"
echo "  PASS: controls_and_segments_output.txt reproduced byte-for-byte (0 diff lines)."

echo "[4/5] Running M10 classical controls & Quagmire/CTAK/PTAK sweeps (byte-for-byte diff)..."
if "$TMPDIR_WORK/k4_open_p22_and_m10" "$TMPDIR_WORK/nonexistent_kw.txt" >/dev/null 2>&1; then
  echo "FAIL: missing-wordlist error guard did not exit non-zero" >&2
  exit 1
fi
"$TMPDIR_WORK/k4_open_p22_and_m10" "$TMPDIR_WORK/kw_alphabets.txt" > "$TMPDIR_WORK/m10_out.txt"
diff -u "$REPO_ROOT/reports/open_p22_and_m10_output.txt" "$TMPDIR_WORK/m10_out.txt"
echo "  PASS: open_p22_and_m10_output.txt reproduced byte-for-byte (0 diff lines; CLI guard verified)."

if [[ "$FAST_MODE" -eq 1 ]]; then
  echo "[5/5] Skipping ~77s full 1,000,000-shuffle run (--fast mode); compile + SHA-256 already verified."
  echo "============================================================================"
  echo "ALL FAST KRYPTOS K4 VERIFICATION CHECKS PASSED BYTE-FOR-BYTE"
  echo "============================================================================"
else
  echo "[5/5] Running full 1,000,000-shuffle C++20 certification (~77s, byte-for-byte diff)..."
  "$TMPDIR_WORK/k4_2adic_certify_v2" > "$TMPDIR_WORK/cert_out.txt"
  diff -u "$REPO_ROOT/reports/certify_v2_1M_output.txt" "$TMPDIR_WORK/cert_out.txt"
  echo "  PASS: certify_v2_1M_output.txt reproduced byte-for-byte (0 diff lines)."
  echo "============================================================================"
  echo "ALL KRYPTOS K4 VERIFICATION CHECKS PASSED BYTE-FOR-BYTE"
  echo "============================================================================"
fi
