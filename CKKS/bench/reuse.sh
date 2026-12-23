#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1
/usr/bin/c++ -O3 -std=c++17 -fopenmp -Ireuse/src boot.cpp \
    r/CMakeFiles/CKKS.dir/src/bootstrapping/*.o r/libmaintest.a \
    -L/usr/local/lib -lntl -lgmpxx -lgmp -o r/boot
mkfifo rctl rack
taskset -c 48 perf record -D -1 --control fifo:rctl,rack -e cycles:u -o r.perf ./r/boot 2 rctl rack > r.profile.log &
pid=$!
taskset -c 16 ./r/boot 4 > r.online
wait "$pid"
taskset -c 16 ./r/boot 4 > r2.online
taskset -c 16 ./r/boot 4 > r3.online
perf report -i r.perf --stdio --no-children --percent-limit 1 | cut -c1-110 > r.report

/usr/bin/c++ -O3 -std=c++17 -fopenmp -Ireuse/src keys.cpp \
    r/CMakeFiles/CKKS.dir/src/bootstrapping/*.o r/libmaintest.a \
    -L/usr/local/lib -lntl -lgmpxx -lgmp -o r/keys
taskset -c 22-25 ./r/keys > keys.log
