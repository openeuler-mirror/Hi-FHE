# OpenFHE N=65536 (24Q + 6P) CKKS 自举对照基准

本目录存放 `N=65536`（`32768` 满槽、`24Q + 6P`）参数下的 OpenFHE CKKS 自举单线程对照基准源码、可移植复现脚本、有序模数清单与实测精简结果。

## 1. 测试环境与参数配置

- **硬件与系统**：Kunpeng 920 双路 64 核 (`aarch64`)，openEuler 22.03 (`Linux 5.10.0 aarch64`)
- **软件与编译**：OpenFHE `1.0.4` (`MATHBACKEND=4`, `NATIVEINT=64`)，GCC `11.2.0` (`-O3 -std=c++17 -fopenmp`)
- **执行方式**：单线程 `OMP_NUM_THREADS=1`、`OMP_PROC_BIND=true`、`taskset -c 48` 固定单核；排除上下文初始化、自举预计算及密钥生成后，执行 **1 次预热 + 3 次正式计时**。

| 参数项 | 配置值 | 说明 |
| --- | --- | --- |
| `RingDimension (N)` / `Slots` | `65536` / `32768` | `N / 2` 满槽打包，输入实数 `(i % 10) / 10.0` |
| `sizeQ (L)` | `24` (`MultiplicativeDepth = 23`) | `FirstModSize = 54` (`Q[0] = 18014398506729473`), `ScalingModSize = 53`, `log2(Q) = 1273.00` |
| `sizeP (K)` | `6` (`HYBRID`, `numLargeDigits = 4`) | `6` 个 60-bit 特殊模数，`log2(P) = 360.00`, `log2(QP) = 1633.00` |
| `ScalingTechnique` / `SecurityLevel` | `FIXEDMANUAL` / `HEStd_128_classic` | 原生通过 128-bit 经典安全校验 |
| `SecretKeyDist` / `levelBudget` | `SPARSE_TERNARY` (`h = 64`) / `{3, 3}` | 对齐稀疏三元私钥与 `3 + 3` 折叠层预算 |
| 输入密文剩余 Q | `2 / 24` (`Q[0..1]`, `level = 22`) | `NoiseScaleDeg = 1` |

## 2. 实测精简结果

完整结构化指标见 `results_24q6p.txt`，全部 `24Q + 6P` 有序素数清单见 `moduli_24q6p.txt`。

| 指标项 | 实测值 | 备注 |
| --- | --- | --- |
| 预热耗时（1 次，排除统计） | `68.622 s` (`68,621.912 ms`) | `EvalBootstrap` |
| 正式计时（3 次） | `68.539 s` / `68.439 s` / `68.476 s` | `SD = 41.322 ms` (`0.06%`) |
| **正式计时均值 / 中位数** | **`68.484 s` / `68.476 s`** | `68,484.255 ms` / `68,475.639 ms` |
| 输出剩余 Q 模数 | `10 / 24` (`NoiseScaleDeg = 2`) | 若再执行 1 次 `ModReduce` 回 `NoiseScaleDeg = 1` 则等效剩余 `9 / 24` |
| 全槽（32,768）最大复误差 | `5.48361904e-03` (`7.51 bits`) | `slot 9056` |
| 全槽（32,768）复误差 RMSE | `1.18105662e-03` (`9.73 bits`) | 全 32,768 槽统计 |
| 峰值 RSS (`VmHWM`) | `12,258,676 kB` (`11.69 GiB`) | 运行期稳态 `VmRSS = 11.00 GiB` |

> **对标口径说明**：
> 1. **输出尺度**：`FIXEDMANUAL` 模式下 OpenFHE `EvalBootstrap` 在 `SlotsToCoeffs` 末尾保留 `NoiseScaleDeg = 2`（剩余 `10` 个 Q 模数）交由下游按需归约；若对齐末尾显式 `Rescale` 到单倍尺度的实现，则等效剩余 `9` 个 Q 模数。
> 2. **满槽实数路径**：OpenFHE `1.0.4` 在满槽（`slots = N / 2`）自举时面向实数槽，仅评估 **1 棵** Chebyshev 多项式逼近树并在 `SlotsToCoeffs` 后通过共轭相加消去虚部。

## 3. 可移植复现方法

默认在系统已安装 OpenFHE（可通过 `CMAKE_EXTRA_ARGS="-DOpenFHE_DIR=/path/to/lib/OpenFHE"` 指定路径）的 Linux 环境下直接运行脚本。脚本默认在系统临时目录完成构建并在退出时自动清理，不在代码树内生成任何二进制文件：

```bash
# 运行完整基准（默认单线程 OMP_NUM_THREADS=1，绑核 CPU_CORE=48，1 次预热 + 3 次计时）
bash CKKS/bench/n16/openfhe/run_bench.sh

# 仅快速验证参数并导出有序 24Q+6P 模数清单（耗时 < 1 秒）
CPU_CORE="" bash CKKS/bench/n16/openfhe/run_bench.sh --dump-only --q-out /tmp/moduli_24q6p.txt
```

## 4. 文件说明

- `CMakeLists.txt`：OpenFHE CMake 构建脚本
- `bench_openfhe_n16_24q6p.cpp`：`N=65536 (24Q + 6P)` 自举基准与模数导出程序
- `run_bench.sh`：树外临时构建与单线程绑核复现脚本
- `moduli_24q6p.txt`：有序 `Q[0..23]` 与 `P[0..5]` 模数、原根及 C++ 数组初始化清单
- `results_24q6p.txt`：脱敏精简实测结果记录