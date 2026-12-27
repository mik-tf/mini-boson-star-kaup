#!/usr/bin/env bash
# Build mbs_kaup_cert.c and mbs_branch_cert.c at -O0, -O2, and UBSan, run both
# (sharded deterministically for the continuous branch cover), require
# byte-identical -O0 == -O2 == UBSan outputs, verify exact 112-task membership,
# and audit machine code for zero-libm, zero-FMA, zero-hwsqrt, zero-x87 on all 4 binaries.
set -euo pipefail
cd "$(dirname "$0")"
CC=${CC:-gcc}
SHARDS=${SHARDS:-8}
rm -rf build
mkdir -p build ../results
FLAGS="-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin"

PYTHON=${PYTHON:-python3}
# 0. Symbolic CAS verification (85 exact zero-residual first-principles identities)
if [ "${SKIP_CAS:-0}" != "1" ]; then
  $PYTHON derive_puls_coeffs.py > ../results/derive_puls_coeffs.txt
  tail -n 1 ../results/derive_puls_coeffs.txt | grep -qx 'ALL SYMBOLIC CAS DERIVATIONS PASSED WITH EXACT ZERO RESIDUAL.'
fi

for O in O0 O2; do
  $CC $FLAGS -$O -o build/cert_kaup_$O mbs_kaup_cert.c
  $CC $FLAGS -$O -o build/cert_branch_$O mbs_branch_cert.c
done
UBFLAGS="$FLAGS -O2 -fsanitize=undefined -fno-sanitize-recover=all"
$CC $UBFLAGS -o build/cert_kaup_ubsan mbs_kaup_cert.c
$CC $UBFLAGS -o build/cert_branch_ubsan mbs_branch_cert.c

# 1. Run Kaup turning-point + spectral-isolation + continuation certifier (-O0, -O2, UBSan)
./build/cert_kaup_O0 > build/kaup_O0.txt & pk0=$!
./build/cert_kaup_O2 > build/kaup_O2.txt & pk2=$!
./build/cert_kaup_ubsan > build/kaup_ubsan.txt & pku=$!
wait "$pk0"
wait "$pk2"
wait "$pku"

cmp build/kaup_O0.txt build/kaup_O2.txt
cmp build/kaup_O2.txt build/kaup_ubsan.txt
tail -n 1 build/kaup_O2.txt | grep -qx 'ALL CHECKS PASSED'
cp build/kaup_O2.txt ../results/results_cert.txt

# 2. Run continuous global branch certifier across SHARDS deterministic shards (-O2, -O0, and UBSan)
for O in O2 O0 ubsan; do
  pids=()
  for ((k=0; k<SHARDS; k++)); do
    ./build/cert_branch_$O --shard "$k" "$SHARDS" > "build/branch_${O}_s${k}.txt" &
    pids+=($!)
  done
  for p in "${pids[@]}"; do
    wait "$p"
  done
  : > "build/branch_${O}.txt"
  for ((k=0; k<SHARDS; k++)); do
    tail -n 1 "build/branch_${O}_s${k}.txt" | grep -qx 'SHARD PASSED'
    cat "build/branch_${O}_s${k}.txt" >> "build/branch_${O}.txt"
  done
  [ "$(grep -c '^  task\[[0-9]\{3\}\].*: PASS' "build/branch_${O}.txt")" -eq 112 ]
  [ "$(grep -c '^  task\[[0-9]\{3\}\].*sub-Kaup.*: PASS' "build/branch_${O}.txt")" -eq 74 ]
  [ "$(grep -c '^  task\[[0-9]\{3\}\].*super-Kaup.*: PASS' "build/branch_${O}.txt")" -eq 38 ]
  grep -q 'sigma0=0.250000 canonical bracket == task\[062\] left & right covering leaves: PASS' "build/branch_${O}.txt"
  grep -q 'sigma0=0.350000 canonical bracket == task\[099\] left & right covering leaves: PASS' "build/branch_${O}.txt"
done

cmp build/branch_O0.txt build/branch_O2.txt
cmp build/branch_O2.txt build/branch_ubsan.txt
cp build/branch_O2.txt ../results/results_branch_cert.txt

./build/cert_branch_O2 --shard 0 112 > build/branch_s0.txt
./build/cert_branch_O2 --shard 73 112 > build/branch_s73.txt
./build/cert_branch_O2 --shard 74 112 > build/branch_s74.txt
./build/cert_branch_ubsan --shard 0 112 > build/branch_s0_ubsan.txt
./build/cert_branch_ubsan --shard 73 112 > build/branch_s73_ubsan.txt
./build/cert_branch_ubsan --shard 74 112 > build/branch_s74_ubsan.txt
cmp build/branch_s0.txt build/branch_s0_ubsan.txt
cmp build/branch_s73.txt build/branch_s73_ubsan.txt
cmp build/branch_s74.txt build/branch_s74_ubsan.txt
cat build/branch_s0.txt build/branch_s73.txt build/branch_s74.txt > ../results/results_branch_spot.txt
grep -c '^SHARD PASSED$' ../results/results_branch_spot.txt | grep -qx '3'

# 3. Cross-check all 9 Kaup-to-rescaled bridge source-funnel exports vs imports
awk '/\[BRIDGE-EXPORT\]/ { sub(/^.*\[BRIDGE-EXPORT\] /, ""); print }' ../results/results_cert.txt > build/bridge_export.txt
awk '/\[BRIDGE-IMPORT\]/ { sub(/^.*\[BRIDGE-IMPORT\] /, ""); sub(/ \| .*$/, ""); print }' ../results/results_branch_cert.txt > build/bridge_import.txt
[ "$(wc -l < build/bridge_export.txt)" -eq 9 ]
cmp build/bridge_export.txt build/bridge_import.txt

# 4. Disassembly and dynamic-link audit on all 4 binaries (no || true swallowing tool failures)
count_insns() {
  local bin="$1" pat="$2" disasm
  disasm="$(objdump -d --no-show-raw-insn "$bin")"
  [ -n "$disasm" ]
  printf '%s\n' "$disasm" | awk -F'\t' -v pat="$pat" 'NF>=2 { mn=$2; sub(/[[:space:]].*$/, "", mn); if (mn ~ pat) c++ } END { print c+0 }'
}
count_libm() {
  local bin="$1" libs
  libs="$(ldd "$bin")"
  [ -n "$libs" ]
  printf '%s\n' "$libs" | awk '/libm\./ { c++ } END { print c+0 }'
}
{
  echo "compiler: $($CC --version | head -n 1)"
  echo "flags: $FLAGS"
  echo "ubsan_flags: $UBFLAGS"
  echo "shards: $SHARDS"
  echo "parity: -O0 == -O2 == UBSan byte-identical via cmp on mbs_kaup_cert and ${SHARDS}-shard mbs_branch_cert (112 tasks: 74 sub-Kaup + 38 super-Kaup) plus 3 spot shards (0, 73, 74 of 112)"
  echo "bridge_transfer: 9/9 [BRIDGE-EXPORT] == [BRIDGE-IMPORT] exact source-funnel match"
  for name in kaup branch; do
    for O in O0 O2; do
      b="build/cert_${name}_${O}"
      f=$(count_insns "$b" '^vf(n?m)(add|sub)')
      q=$(count_insns "$b" '^(v?sqrt[sp][sd]|fsqrt)$')
      x=$(count_insns "$b" '^(f(ld|st|add|sub|mul|div|ild|ist)[a-z0-9]*|fsin|fcos|fsincos|fptan|fpatan|fyl2x|fyl2xp1|f2xm1)$')
      m=$(count_libm "$b")
      echo "${name}_${O}: FMA=$f fma=$f hwsqrt=$q x87=$x libm=$m"
      [ "$f$q$x$m" = "0000" ]
    done
  done
  (cd .. && sha256sum code/derive_puls_coeffs.py code/mbs_kaup_cert.c code/mbs_branch_cert.c results/derive_puls_coeffs.txt results/results_cert.txt results/results_branch_cert.txt results/results_branch_spot.txt)
} > ../results/audit_cert.txt
cp ../results/audit_cert.txt ./c99_audit.log

rm -rf ./build
echo "=== KAUP CERT ==="
cat ../results/results_cert.txt
echo "=== AUDIT ==="
cat ../results/audit_cert.txt
