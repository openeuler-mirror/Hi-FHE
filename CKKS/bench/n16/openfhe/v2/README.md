# OpenFHE 1.0.4 V2 对照驱动与 20Q 基础算子微基准

本目录存放无机器私有路径、无 `perf` 依赖的可移植 OpenFHE 1.0.4 单线程对照源码与复现脚本（仅含源码与脚本，不收录历史受干扰实测结果及二进制产物）：

- `CMakeLists.txt`：可移植 CMake 构建脚本（生成 `libstage_timer.so`、`bench_bootstrap_stages`、`bench_20q_ops`）
- `stage_timer.cpp`：面向 OpenFHE 1.0.4 的 `LD_PRELOAD` 分段计时动态库（仅包裹原生自举与内部算子调用，不改动算法路径）
- `bench_bootstrap_stages.cpp`：`N=65536`（`32768` 满槽、`24Q + 6P`）自举单线程分段计时驱动（无命令行参数，1 次未计时预热 + 1 次分段计时）
- `bench_20q_ops.cpp`：同参数剩余 `20Q`（`level=4`、`scale=2^53`）单线程基础算子微基准驱动（`EvalSquare` 含重线性化 + 1 次 `ModReduceInPlace`、常规路径预生成密钥 `EvalRotate(ct, +1)`，各 1 次预热 + 3 次计时取中位数与全槽误差，计时不含建上下文与加解密）
- `run_v2.sh`：树外临时构建与标准单线程绑核运行脚本（退出自动清理构建目录）

## 参数配置（与 N16 24Q6P 对照基准一致）

| 参数项 | 配置值 |
| --- | --- |
| `RingDim` / `BatchSize` | `65536` / `32768`（满槽，输入 `(i % 10) / 10.0`） |
| `MultiplicativeDepth` / `Q, P` | `23` / `24Q + 6P`（`HYBRID`, `numLargeDigits=4`） |
| `FirstModSize` / `ScalingModSize` | `54` / `53`（`FIXEDMANUAL`） |
| `SecretKeyDist` / `SecurityLevel` | `SPARSE_TERNARY` (`h=64`) / `HEStd_128_classic` |
| 自举输入 / `levelBudget` | `level=22`（剩余 `2Q`） / `{3, 3}` |
| 20Q 微基准输入 | `level=4`（剩余 `20Q`，`NoiseScaleDeg=1`，`scale=2^53`） |

## 复现命令

标准运行环境为单线程交错 NUMA 绑核：`OMP_NUM_THREADS=1 numactl --interleave=0,1 taskset -c 16`。其中 `LD_PRELOAD` **仅**作用于自举分段计时动态库，且自举程序不接受任何命令行参数。

### 方式一：使用树外构建脚本（推荐）

```bash
# 1) 仅运行 OpenFHE 自举分段计时（LD_PRELOAD 仅注入 bench_bootstrap_stages，无命令行参数）
bash CKKS/bench/n16/openfhe/v2/run_v2.sh bootstrap

# 2) 仅运行 20Q 基础算子微基准（Square+Rescale 与 LeftRotate(1) 各 3 次中位数）
bash CKKS/bench/n16/openfhe/v2/run_v2.sh 20q

# 3) 依次运行上述两项（支持 CMAKE_EXTRA_ARGS="-DOpenFHE_DIR=/path/to/lib/OpenFHE" 覆盖安装路径）
bash CKKS/bench/n16/openfhe/v2/run_v2.sh all
```

### 方式二：手工树外编译与直接运行

```bash
BUILD_DIR="$(mktemp -d)"
cmake -S CKKS/bench/n16/openfhe/v2 -B "$BUILD_DIR" -DCMAKE_BUILD_TYPE=Release
cmake --build "$BUILD_DIR" -j8

# 自举分段计时（LD_PRELOAD 仅加载 libstage_timer.so，无命令行参数）
OMP_NUM_THREADS=1 OMP_PROC_BIND=true \
  numactl --interleave=0,1 taskset -c 16 \
  env LD_PRELOAD="$BUILD_DIR/libstage_timer.so" \
  "$BUILD_DIR/bench_bootstrap_stages"

# 20Q 基础算子微基准
OMP_NUM_THREADS=1 OMP_PROC_BIND=true \
  numactl --interleave=0,1 taskset -c 16 \
  "$BUILD_DIR/bench_20q_ops"

rm -rf "$BUILD_DIR"
```
