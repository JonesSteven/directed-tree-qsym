#!/bin/sh
# Verify Conjectures 1.2 (Kbar_P) and 1.1 (X_G) for all oriented trees on n vertices.
# Usage: tools/verify.sh n [jobs] [seed]
# Writes data/n<n>/{K,X}_<res>.bin and results/n<n>.txt.
set -eu
n=$1
jobs=${2:-$(sysctl -n hw.ncpu 2>/dev/null || nproc)}
seed=${3:-20261130}
root=$(cd "$(dirname "$0")/.." && pwd)
data="$root/data/n$n"
mkdir -p "$data" "$root/results"
rm -f "$data"/*.bin
start=$(date +%s)
gentreeg -q -p "$n" > "$data/trees.txt"
i=0
while [ $i -lt "$jobs" ]; do
  ( awk -v m="$jobs" -v r="$i" '(NR - 1) % m == r' "$data/trees.txt" | FP_TREE_STRIDE=$jobs FP_TREE_RES=$i \
      "$root/build/fp" "$n" "$seed" "$data/K_$i.bin" "$data/X_$i.bin" 2>"$data/log_$i.txt" ) &
  i=$((i + 1))
done
wait
mid=$(date +%s)
expected=$(python3 -I -c "import sys; sys.path.insert(0, '$root/tools'); import qsym; print(qsym.oriented_tree_counts($n)[$n])")
"$root/build/distinct" "$data"/K_*.bin > "$data/K_distinct.txt"
"$root/build/distinct" "$data"/X_*.bin > "$data/X_distinct.txt"
end=$(date +%s)
K=$(tail -1 "$data/K_distinct.txt")
X=$(tail -1 "$data/X_distinct.txt")
kc=$(grep -c '^COLLISION' "$data/K_distinct.txt" || true)
xc=$(grep -c '^COLLISION' "$data/X_distinct.txt" || true)
trees=$(awk -F'[ =]' '{s+=$2} END {print s}' "$data"/log_*.txt)
gtrees=$(gentreeg -u "$n" 2>&1 | awk '/trees generated/ {print $2}')
if [ "$trees" != "$gtrees" ] || [ "$trees" != "$(wc -l < "$data/trees.txt" | tr -d ' ')" ]; then
  echo "ERROR: processed $trees free trees, gentreeg reports $gtrees" >&2; exit 1
fi
{
  echo "n=$n seed=$seed jobs=$jobs commit=$(git -C "$root" rev-parse --short HEAD 2>/dev/null || echo none)"
  echo "free_trees=$trees orientations=$((trees * (1 << (n - 1)))) A000238=$expected"
  echo "Kbar: $K collision_records=$kc"
  echo "X:    $X collision_records=$xc"
  echo "fingerprint_seconds=$((mid - start)) merge_seconds=$((end - mid))"
  kd=$(echo "$K" | awk '{print $4}')
  xd=$(echo "$X" | awk '{print $4}')
  if [ "$kd" = "$expected" ] && [ "$kc" = 0 ]; then echo "VERIFIED Conj 1.2 (and hence 1.1) for n=$n"; else echo "NOT VERIFIED Conj 1.2 for n=$n"; fi
  if [ "$xd" = "$expected" ] && [ "$xc" = 0 ]; then echo "VERIFIED Conj 1.1 for n=$n"; else echo "NOT VERIFIED Conj 1.1 for n=$n"; fi
} | tee "$root/results/n$n.txt"
