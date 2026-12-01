#!/bin/sh
# Low-disk verification of Conjecture 1.2 (hence 1.1) for large n.
# Only Kbar_P is fingerprinted.  Fingerprint keys are partitioned by
# key0 mod B; each pass recomputes all fingerprints but keeps one bucket, so
# distinct counts add up across passes.
# Usage: tools/verify_k_bucketed.sh n [jobs] [buckets] [seed]
set -eu
n=$1
jobs=${2:-$(sysctl -n hw.ncpu 2>/dev/null || nproc)}
B=${3:-4}
seed=${4:-20261130}
root=$(cd "$(dirname "$0")/.." && pwd)
data="$root/data/n${n}b"
mkdir -p "$data" "$root/results"
rm -f "$data"/*
gentreeg -q -p "$n" > "$data/trees.txt"
gtrees=$(gentreeg -u "$n" 2>&1 | awk '/trees generated/ {print $2}')
[ "$gtrees" = "$(wc -l < "$data/trees.txt" | tr -d ' ')" ] || { echo "tree count mismatch" >&2; exit 1; }
expected=$(python3 -I -c "import sys; sys.path.insert(0, '$root/tools'); import qsym; print(qsym.oriented_tree_counts($n)[$n])")
start=$(date +%s)
total=0
coll=0
b=0
out="$root/results/n${n}_K_bucketed.txt"
: > "$out.tmp"
while [ $b -lt "$B" ]; do
  i=0
  while [ $i -lt "$jobs" ]; do
    ( awk -v m="$jobs" -v r="$i" '(NR - 1) % m == r' "$data/trees.txt" | \
        FP_KONLY=1 FP_BUCKETS=$B FP_BUCKET=$b FP_TREE_STRIDE=$jobs FP_TREE_RES=$i \
        "$root/build/fp" "$n" "$seed" "$data/K_$i.bin" "$data/X_$i.bin" 2>"$data/log_$i.txt" ) &
    i=$((i + 1))
  done
  wait
  trees=$(awk -F'[ =]' '{s+=$2} END {print s}' "$data"/log_*.txt)
  [ "$trees" = "$gtrees" ] || { echo "processed $trees trees, expected $gtrees" >&2; exit 1; }
  "$root/build/distinct" "$data"/K_*.bin > "$data/K_distinct_$b.txt"
  d=$(tail -1 "$data/K_distinct_$b.txt" | awk '{print $4}')
  c=$(grep -c '^COLLISION' "$data/K_distinct_$b.txt" || true)
  grep '^COLLISION' "$data/K_distinct_$b.txt" >> "$out.tmp" || true
  echo "bucket $b/$B: distinct=$d collision_records=$c elapsed=$(( $(date +%s) - start ))s"
  total=$((total + d))
  coll=$((coll + c))
  rm -f "$data"/K_*.bin "$data"/X_*.bin
  b=$((b + 1))
done
{
  echo "n=$n seed=$seed jobs=$jobs buckets=$B commit=$(git -C "$root" rev-parse --short HEAD 2>/dev/null || echo none) mode=Kbar-only"
  echo "free_trees=$gtrees orientations=$((gtrees * (1 << (n - 1)))) A000238=$expected"
  echo "Kbar: distinct $total collision_records=$coll"
  echo "seconds=$(( $(date +%s) - start ))"
  if [ "$total" = "$expected" ] && [ "$coll" = 0 ]; then echo "VERIFIED Conj 1.2 (and hence 1.1) for n=$n"; else echo "NOT VERIFIED Conj 1.2 for n=$n"; fi
  cat "$out.tmp"
} | tee "$out"
rm -f "$out.tmp"
