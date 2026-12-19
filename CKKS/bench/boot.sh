#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
flags=()
runs=(b1 o1 o2 b2)
rounds=1
if [[ ${1:-} == warm ]]; then
    runs=(b1 o1)
    rounds=3
    flags=(-DWARM_KEYS -Wl,--wrap=_ZN6Scheme13AddLeftRotKeyER9SecretKeyl)
fi
for d in b o; do
    /usr/bin/c++ -O3 -std=c++17 -fopenmp -Ibase/src "${flags[@]}" boot.cpp \
        "$d"/CMakeFiles/CKKS.dir/src/bootstrapping/*.o "$d"/libmaintest.a \
        -L/usr/local/lib -lntl -lgmpxx -lgmp -o "$d"/boot
done
mkfifo ctl ack
for d in b o; do
    taskset -c 48 perf record -D -1 --control fifo:ctl,ack -e cycles:u -o "$d".perf ./"$d"/boot 1 ctl ack > "$d".profile.log
    perf report -i "$d".perf --stdio --no-children --percent-limit 1 | cut -c1-110 > "$d".report
done
for run in "${runs[@]}"; do
    taskset -c 16 ./"${run:0:1}"/boot "$rounds" > "$run".online
done
