#!/bin/sh
# Replay the certificate: build at -O2 and -O0 with strict flags, audit the machine code,
# run all 39 slabs in two overlapping halves (two processes at a time), and compare the outputs.
# Usage: sh replay.sh <existing build directory>
set -eu
D="${1:?build directory}"; cd "$(dirname "$0")"
F="-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"
for O in 2 0; do gcc $F -O$O -o "$D/cert_O$O" proca_cert.c; done
for O in 2 0; do
  objdump -d --no-show-raw-insn "$D/cert_O$O" > "$D/dis_O$O"
  c() { grep -cE "$1" "$D/dis_O$O" || true; }
  echo "O$O: fma $(c 'vfn?m(add|sub)') hwsqrt $(c 'v?sqrt[sp][sd]') x87 $(c ':[[:space:]]+f(ld|st|add|mul|sub|div|ild|ist|sqrt|xch)') libm $(ldd "$D/cert_O$O" | grep -c libm || true)"
done
for O in 2 0; do
  "$D/cert_O$O" 0 20 > "$D/a_O$O.txt" & p=$!
  "$D/cert_O$O" 19 39 > "$D/b_O$O.txt"; wait $p
done
for h in a b; do
  s2=$(sha256sum < "$D/${h}_O2.txt" | cut -d' ' -f1); s0=$(sha256sum < "$D/${h}_O0.txt" | cut -d' ' -f1)
  [ "$s0" = "$s2" ] || { echo "half $h: O0 and O2 outputs differ"; exit 1; }
  echo "half $h: -O0 == -O2, byte-identical, SHA-256 $s2"; tail -n 1 "$D/${h}_O2.txt"
done
