#!/usr/bin/env bash
# Fast reproducible verification script supporting subcommands:
#   replay.sh kaup [OUT_DIR]        -> -O2 mbs_kaup_cert + FMA=0 audit -> {OUT_DIR}/results_cert.txt
#   replay.sh branch [OUT_DIR]      -> 8-shard -O2 mbs_branch_cert + FMA=0 audit -> {OUT_DIR}/results_branch_cert.txt
#   replay.sh branch-spot [OUT_DIR] -> -O0 == -O2 mbs_branch_cert shards 0/73/74 -> {OUT_DIR}/results_branch_spot.txt
#   replay.sh ubsan [OUT_DIR]       -> UBSan (-fsanitize=undefined -fno-sanitize-recover=all) on kaup + branch spot
#   replay.sh [all [OUT_DIR]]       -> CAS (85 checks) + -O0/-O2/UBSan build/audit + kaup (-O0==-O2==UBSan) + branch-spot (shard 0 -O0==-O2==UBSan, shards 73/74 -O2)
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PAPER_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
MODE="${1:-all}"
if [ "$MODE" = "kaup" ] || [ "$MODE" = "branch" ] || [ "$MODE" = "branch-spot" ] || [ "$MODE" = "ubsan" ] || [ "$MODE" = "all" ]; then
  OUT_DIR="${2:-$SCRIPT_DIR/build_replay}"
else
  OUT_DIR="$MODE"
  MODE="all"
fi
# Always start from a fresh output directory (never reuse stale certificates)
rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR"
CC=${CC:-gcc}
PYTHON=${PYTHON:-python3}
FLAGS="-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin"

audit_bin() {
  local b="$1" label="$2"
  local disasm libs f q x m
  disasm="$(objdump -d --no-show-raw-insn "$b")"
  [ -n "$disasm" ]
  libs="$(ldd "$b")"
  [ -n "$libs" ]
  f=$(printf '%s\n' "$disasm" | awk -F'\t' 'NF>=2 { mn=$2; sub(/[[:space:]].*$/, "", mn); if (mn ~ /^vf(n?m)(add|sub)/) c++ } END { print c+0 }')
  q=$(printf '%s\n' "$disasm" | awk -F'\t' 'NF>=2 { mn=$2; sub(/[[:space:]].*$/, "", mn); if (mn ~ /^(v?sqrt[sp][sd]|fsqrt)$/) c++ } END { print c+0 }')
  x=$(printf '%s\n' "$disasm" | awk -F'\t' 'NF>=2 { mn=$2; sub(/[[:space:]].*$/, "", mn); if (mn ~ /^(f(ld|st|add|sub|mul|div|ild|ist)[a-z0-9]*|fsin|fcos|fsincos|fptan|fpatan|fyl2x|fyl2xp1|f2xm1)$/) c++ } END { print c+0 }')
  m=$(printf '%s\n' "$libs" | awk '/libm\./ { c++ } END { print c+0 }')
  echo "${label}: FMA=$f hwsqrt=$q x87=$x libm=$m" >&2
  [ "$f$q$x$m" = "0000" ]
}

if [ "$MODE" = "kaup" ]; then
  $CC $FLAGS -O2 -o "$OUT_DIR/cert_kaup_O2" "$SCRIPT_DIR/mbs_kaup_cert.c"
  audit_bin "$OUT_DIR/cert_kaup_O2" "kaup_O2"
  "$OUT_DIR/cert_kaup_O2" > "$OUT_DIR/results_cert.txt"
  tail -n 1 "$OUT_DIR/results_cert.txt" | grep -qx 'ALL CHECKS PASSED'
  exit 0
fi

if [ "$MODE" = "branch" ]; then
  SHARDS=${SHARDS:-8}
  $CC $FLAGS -O2 -o "$OUT_DIR/cert_branch_O2" "$SCRIPT_DIR/mbs_branch_cert.c"
  audit_bin "$OUT_DIR/cert_branch_O2" "branch_O2"
  pids=()
  for ((k=0; k<SHARDS; k++)); do
    "$OUT_DIR/cert_branch_O2" --shard "$k" "$SHARDS" > "$OUT_DIR/branch_O2_s${k}.txt" &
    pids+=($!)
  done
  for p in "${pids[@]}"; do
    wait "$p"
  done
  : > "$OUT_DIR/results_branch_cert.txt"
  for ((k=0; k<SHARDS; k++)); do
    tail -n 1 "$OUT_DIR/branch_O2_s${k}.txt" | grep -qx 'SHARD PASSED'
    cat "$OUT_DIR/branch_O2_s${k}.txt" >> "$OUT_DIR/results_branch_cert.txt"
  done
  [ "$(grep -c '^  task\[[0-9]\{3\}\].*: PASS' "$OUT_DIR/results_branch_cert.txt")" -eq 112 ]
  exit 0
fi

if [ "$MODE" = "branch-spot" ]; then
  for O in O0 O2; do
    $CC $FLAGS -$O -o "$OUT_DIR/cert_branch_$O" "$SCRIPT_DIR/mbs_branch_cert.c"
    audit_bin "$OUT_DIR/cert_branch_$O" "branch_$O"
  done
  "$OUT_DIR/cert_branch_O0" --shard 0 112 > "$OUT_DIR/branch_s0_O0.txt"
  "$OUT_DIR/cert_branch_O2" --shard 0 112 > "$OUT_DIR/branch_s0_O2.txt"
  cmp "$OUT_DIR/branch_s0_O0.txt" "$OUT_DIR/branch_s0_O2.txt"
  sha256sum "$OUT_DIR/branch_s0_O0.txt" "$OUT_DIR/branch_s0_O2.txt" >&2
  "$OUT_DIR/cert_branch_O2" --shard 73 112 > "$OUT_DIR/branch_s73_O2.txt"
  "$OUT_DIR/cert_branch_O2" --shard 74 112 > "$OUT_DIR/branch_s74_O2.txt"
  cat "$OUT_DIR/branch_s0_O2.txt" "$OUT_DIR/branch_s73_O2.txt" "$OUT_DIR/branch_s74_O2.txt" > "$OUT_DIR/results_branch_spot.txt"
  grep -c '^SHARD PASSED$' "$OUT_DIR/results_branch_spot.txt" | grep -qx '3'
  exit 0
fi

if [ "$MODE" = "ubsan" ]; then
  UBFLAGS="$FLAGS -O2 -fsanitize=undefined -fno-sanitize-recover=all"
  $CC $UBFLAGS -o "$OUT_DIR/cert_kaup_ubsan" "$SCRIPT_DIR/mbs_kaup_cert.c"
  $CC $UBFLAGS -o "$OUT_DIR/cert_branch_ubsan" "$SCRIPT_DIR/mbs_branch_cert.c"
  "$OUT_DIR/cert_kaup_ubsan" > "$OUT_DIR/kaup_ubsan.txt"
  tail -n 1 "$OUT_DIR/kaup_ubsan.txt" | grep -qx 'ALL CHECKS PASSED'
  "$OUT_DIR/cert_branch_ubsan" --shard 0 112 > "$OUT_DIR/branch_s0_ubsan.txt"
  "$OUT_DIR/cert_branch_ubsan" --shard 73 112 > "$OUT_DIR/branch_s73_ubsan.txt"
  "$OUT_DIR/cert_branch_ubsan" --shard 74 112 > "$OUT_DIR/branch_s74_ubsan.txt"
  grep -qx 'SHARD PASSED' <(tail -n 1 "$OUT_DIR/branch_s0_ubsan.txt")
  grep -qx 'SHARD PASSED' <(tail -n 1 "$OUT_DIR/branch_s73_ubsan.txt")
  grep -qx 'SHARD PASSED' <(tail -n 1 "$OUT_DIR/branch_s74_ubsan.txt")
  echo "UBSAN PASSED: zero undefined behavior on mbs_kaup_cert and mbs_branch_cert"
  exit 0
fi

$PYTHON "$SCRIPT_DIR/derive_puls_coeffs.py" > "$OUT_DIR/derive_puls_coeffs.txt"
tail -n 1 "$OUT_DIR/derive_puls_coeffs.txt" | grep -qx 'ALL SYMBOLIC CAS DERIVATIONS PASSED WITH EXACT ZERO RESIDUAL.'
cmp "$OUT_DIR/derive_puls_coeffs.txt" "$PAPER_DIR/results/derive_puls_coeffs.txt"

for O in O0 O2; do
  $CC $FLAGS -$O -o "$OUT_DIR/cert_kaup_$O" "$SCRIPT_DIR/mbs_kaup_cert.c"
  $CC $FLAGS -$O -o "$OUT_DIR/cert_branch_$O" "$SCRIPT_DIR/mbs_branch_cert.c"
  audit_bin "$OUT_DIR/cert_kaup_$O" "kaup_$O"
  audit_bin "$OUT_DIR/cert_branch_$O" "branch_$O"
done

"$OUT_DIR/cert_kaup_O0" > "$OUT_DIR/results_cert_O0.txt"
"$OUT_DIR/cert_kaup_O2" > "$OUT_DIR/results_cert.txt"
cmp "$OUT_DIR/results_cert_O0.txt" "$OUT_DIR/results_cert.txt"
cmp "$OUT_DIR/results_cert.txt" "$PAPER_DIR/results/results_cert.txt"

"$OUT_DIR/cert_branch_O0" --shard 0 112 > "$OUT_DIR/branch_s0_O0.txt"
"$OUT_DIR/cert_branch_O2" --shard 0 112 > "$OUT_DIR/branch_s0_O2.txt"
cmp "$OUT_DIR/branch_s0_O0.txt" "$OUT_DIR/branch_s0_O2.txt"
"$OUT_DIR/cert_branch_O2" --shard 73 112 > "$OUT_DIR/branch_s73_O2.txt"
"$OUT_DIR/cert_branch_O2" --shard 74 112 > "$OUT_DIR/branch_s74_O2.txt"
cat "$OUT_DIR/branch_s0_O2.txt" "$OUT_DIR/branch_s73_O2.txt" "$OUT_DIR/branch_s74_O2.txt" > "$OUT_DIR/results_branch_spot.txt"
cmp "$OUT_DIR/results_branch_spot.txt" "$PAPER_DIR/results/results_branch_spot.txt"

# Cross-check all 9 Kaup-to-rescaled bridge source-funnel exports vs imports
awk '/\[BRIDGE-EXPORT\]/ { sub(/^.*\[BRIDGE-EXPORT\] /, ""); print }' "$OUT_DIR/results_cert.txt" > "$OUT_DIR/bridge_export.txt"
awk '/\[BRIDGE-IMPORT\]/ { sub(/^.*\[BRIDGE-IMPORT\] /, ""); sub(/ \| .*$/, ""); print }' "$OUT_DIR/branch_s0_O2.txt" > "$OUT_DIR/bridge_import.txt"
[ "$(wc -l < "$OUT_DIR/bridge_export.txt")" -eq 9 ]
cmp "$OUT_DIR/bridge_export.txt" "$OUT_DIR/bridge_import.txt"

# UBSan verification on both certifiers (executed paths: full kaup + branch spot shard 0/112)
UBFLAGS="$FLAGS -O2 -fsanitize=undefined -fno-sanitize-recover=all"
$CC $UBFLAGS -o "$OUT_DIR/cert_kaup_ubsan" "$SCRIPT_DIR/mbs_kaup_cert.c"
$CC $UBFLAGS -o "$OUT_DIR/cert_branch_ubsan" "$SCRIPT_DIR/mbs_branch_cert.c"
"$OUT_DIR/cert_kaup_ubsan" > "$OUT_DIR/kaup_ubsan.txt"
cmp "$OUT_DIR/kaup_ubsan.txt" "$OUT_DIR/results_cert.txt"
"$OUT_DIR/cert_branch_ubsan" --shard 0 112 > "$OUT_DIR/branch_s0_ubsan.txt"
cmp "$OUT_DIR/branch_s0_ubsan.txt" "$OUT_DIR/branch_s0_O2.txt"

echo "REPLAY PASSED: FMA=0, UBSan=0 (executed paths), -O0 == -O2 == UBSan (kaup + branch shard 0/112), 9/9 bridge transfer verified"
