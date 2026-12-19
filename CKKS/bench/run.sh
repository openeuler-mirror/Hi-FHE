#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
for d in b o; do
    /usr/bin/c++ -O3 -std=c++17 -fopenmp -Ibase/src t_ntt.cpp \
        "$d"/CMakeFiles/CKKS.dir/src/bootstrapping/*.o "$d"/libmaintest.a \
        -L/usr/local/lib -lntl -lgmpxx -lgmp -o "$d"/test
    taskset -c 18 ./"$d"/test > "$d".check
done
for run in b1 o1 o2 b2; do
    taskset -c 18 ./"${run:0:1}"/test time > "$run".csv
    diff <(cut -d, -f1,3 b1.csv) <(cut -d, -f1,3 "$run".csv)
done
