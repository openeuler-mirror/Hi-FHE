# OpenFHE 1.0.4 N16 24Q6P 无插桩冷 1 热 3 自举复测脚本（V3）

本目录复用 `../v2/bench_bootstrap_stages.cpp` 的 N16 24Q6P 满槽（`32768` 槽）参数与初始化代码，在独立临时构建目录中自动移除 `stage_timer` / `dlfcn` 插桩并改为 **1 轮冷启动（warmup）+ 3 轮热启动（timed）**，逐轮打印耗时、输出层数（`out_Q`、`out_level`、`out_deg`）、全槽复误差（`MaxErr`、`RMSE`）与内存占用（`VmRSS`、`VmHWM`），末尾输出 3 热轮中位数、均值与峰值 RSS。

## 文件说明

- `prepare_v3.py`：读取 `../v2/bench_bootstrap_stages.cpp`（只读不改 `v2/`），在指定构建目录生成无插桩冷 1 热 3 源码 `bench_bootstrap_v3.cpp` 与 `CMakeLists.txt`
- `run_v3.sh`：树外临时编译与单线程绑核执行脚本（无 `LD_PRELOAD`、无 `perf`、退出自动清理构建目录）

## 直接编译与运行命令

### 方式一：一键树外编译并运行（推荐）

```bash
# 默认单线程 OMP_NUM_THREADS=1 OMP_PROC_BIND=true numactl --interleave=0,1 taskset -c 16
LOG_OUT=/tmp/openfhe_v3_warm3.log bash CKKS/bench/n16/openfhe/v3/run_v3.sh
```

### 方式二：分步编译与运行（可复用二进制）

```bash
BUILD_DIR="$(mktemp -d)"
python3 -B CKKS/bench/n16/openfhe/v3/prepare_v3.py "$BUILD_DIR"
cmake -S "$BUILD_DIR" -B "$BUILD_DIR/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$BUILD_DIR/build" -j8

OMP_NUM_THREADS=1 OMP_PROC_BIND=true \
  numactl --interleave=0,1 taskset -c 16 \
  "$BUILD_DIR/build/bench_bootstrap_v3" | tee "$BUILD_DIR/openfhe_v3_warm3.log"

rm -rf "$BUILD_DIR"
```
