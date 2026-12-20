#!/usr/bin/env bash
# Usage: scripts/run_benchmark.sh <tier> <members> <repetitions>   (run from 03_Serial_Baseline/)
# Repeats the SAME input under the same conditions; prints each total wall time and mean/min/stddev.
set -e
TIER=${1:-S}; MEM=${2:-1}; REPS=${3:-5}
[ -x ./serial ] || g++ -O2 -std=c++17 serial.cpp -o serial
mkdir -p benchmark_results; OUT=benchmark_results/tier${TIER}_m${MEM}.txt; : > "$OUT"
for r in $(seq 1 "$REPS"); do
  ./serial tier="$TIER" members="$MEM" outdir=/tmp/smog_bench write_prob=0 > /tmp/smog_bench.log
  T=$(grep '^TOTAL' /tmp/smog_bench.log | awk '{print $3}'); ST=$(grep '^stencil steps' /tmp/smog_bench.log | awk '{print $4}')
  echo "run $r total_s=$T stencil_s=$ST" | tee -a "$OUT"
done
awk '/total_s=/{split($3,a,"=");v[n++]=a[2];s+=a[2]} END{m=s/n; for(i=0;i<n;i++){d+=(v[i]-m)^2; if(i==0||v[i]<mn)mn=v[i]}; printf "tier %s members %s : mean=%.4f s  min=%.4f s  stddev=%.4f s  (n=%d)\n","'$TIER'","'$MEM'",m,mn,sqrt(d/(n>1?n-1:1)),n}' "$OUT" | tee -a "$OUT"
