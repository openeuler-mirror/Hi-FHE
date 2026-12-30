# N16 20Q 同核真实 HMult 与 HRot1 对照基准（Hi-FHE vs OpenFHE 1.0.4）

本目录提供 Hi-FHE（T14 24Q6P）与 OpenFHE 1.0.4 在**同一物理核（CPU 16）、同一 NUMA 策略（`numactl --interleave=0,1`）、同一单线程设置（`OMP_NUM_THREADS=1`, `OMP_PROC_BIND=true`）、同一编译器（GCC 11.2.0）** 下独占串行测量的 20Q 基础算子对照驱动、可移植复现脚本与实测原始日志。

## 1. 测量口径与参数对齐

- **核心参数**：`N = 65536`、`32768` 满槽、`24Q + 6P`（`24` 个 `Q` 模数与 `6` 个 `P` 模数顺序逐项一致，首模数 `54-bit`，缩放模数 `53-bit`，`scale = 2^53`）、`HYBRID dNum = 4`、稀疏三元密钥 `h = 64`、输入剩余 `20Q`（Hi-FHE `l = 20`，OpenFHE `FIXEDMANUAL level = 4`、`NoiseScaleDeg = 1`）。
- **两个不同明文与密文**：
  - `x1[i] = (i % 10) / 10.0` $\to$ 独立加密为 `ct1`（`20Q`）
  - `x2[i] = ((i * 7 + 3) % 11) / 10.0 - 0.5` $\to$ 独立加密为 `ct2`（`20Q`）
- **计时项（每项 1 次预热 + 3 次正式计时取中位数；计时均不含上下文初始化、密钥生成、预计算、加解密与输入拷贝）**：
  1. **真实 `HMult`（含重线性化，不加 `Rescale`）**：两个不同密文相乘 `20Q -> 20Q`（`scale = 2^106`, `deg = 2`）。
     - Hi-FHE：`scheme.Mult(prod, ct1, ct2)`（输出 `prod` 缓冲在计时外预分配并清零，不改写 `ct1`/`ct2`；`Scheme::Mult` 与 `MultAndEqual` 内核一致，库未定义返回新对象的双参 `Mult` 重载）
     - OpenFHE：`cc->EvalMult(ct1, ct2)`（`FIXEDMANUAL` 下执行张量乘 + 重线性化，不自动 rescale）
  2. **真实 `HMult`（含重线性化）+ 1 次 `Rescale`**：`20Q -> 19Q`（`scale ≈ 2^53`, `deg = 1`），同时记录总耗时与 `HMult` / `Rescale` 分段耗时。
     - Hi-FHE：`scheme.Mult(prod, ct1, ct2)` + `scheme.ReScaleByAndEqual(prod, 1)`
     - OpenFHE：`cc->EvalMult(ct1, ct2)` + `cc->ModReduceInPlace(ctProd)`
  3. **普通 `HRot1`（预生成密钥，左旋 1 槽）**：`20Q -> 20Q`（`scale = 2^53`），另附反向旋转 `alt_right_max_r = 0.8` 校验方向无误。
     - Hi-FHE：`scheme.LeftRotate(ct, 1)`（另附 `LeftRotateAndEqual` 原地版供参考）
     - OpenFHE：`cc->EvalRotate(ct1, 1)`

## 2. 独占同核串行实测结果（Kunpeng 920 `aarch64`, GCC 11.2.0, CPU 16, `numactl --interleave=0,1`）

完整逐轮日志见 [results/hi_ops3.txt](results/hi_ops3.txt) 与 [results/openfhe_ops3.txt](results/openfhe_ops3.txt)（测试前主机可用内存 `59 GiB`，无其他计算进程，两库严格串行执行）。

### 2.1 耗时中位数对比（3 轮正式计时，单位 `ms`）

| 算子（剩余 `20Q`，`32768` 满槽） | Hi-FHE (T14) 中位数 | OpenFHE 1.0.4 中位数 | 倍率 (`Hi / OpenFHE`) | Hi-FHE 3 轮 (ms) | OpenFHE 3 轮 (ms) |
| --- | ---: | ---: | ---: | --- | --- |
| **HMult（含 Relin，不加 Rescale）** (`20Q->20Q`) | **1,336.785** | **773.486** | **1.73×** | 1337.640 / 1336.785 / 1333.701 | 773.486 / 773.708 / 772.531 |
| **HMult（含 Relin）+ 1× Rescale** (`20Q->19Q`) | **1,473.182** | **876.224** | **1.68×** | 1473.182 / 1471.242 / 1474.768 | 874.952 / 877.936 / 876.224 |
| — *其中 HMult 段* | *1,352.086* | *771.764* | *1.75×* | 1352.086 / 1350.211 / 1353.620 | 770.404 / 773.276 / 771.764 |
| — *其中 1× Rescale 段* | *121.096* | *104.548* | *1.16×* | 121.096 / 121.031 / 121.148 | 104.548 / 104.660 / 104.460 |
| **普通 HRot1 (`LeftRotate(ct1, 1)`)** (`20Q->20Q`) | **1,243.760** | **730.343** | **1.70×** | 1257.396 / 1236.361 / 1243.760 | 727.433 / 751.816 / 730.343 |
| — *参考：Hi-FHE `LeftRotateAndEqual` 原地版* | *1,229.545* | — | *1.68×* | 1230.984 / 1228.891 / 1229.545 | — |
| **峰值 RSS (`VmHWM`)** | **2.2185 GiB** | **0.5916 GiB** | **3.75×** | `2,326,232 KiB` | `620,340 KiB` |

### 2.2 全槽（`32,768` 槽）误差与输出层数校验

所有运算均直接解密（含不加 `Rescale` 的 `deg=2, scale=2^106` 密文）并与真值 `x1[i] * x2[i]`、`x1[(i+1)%32768]` 比对，全部通过 `1e-10` 级精度校验：

| 算子 | 输出层数 / `log2(scale)` | Hi-FHE `MaxComplex` / `RMSComplex` (`MaxReal`) | OpenFHE `MaxComplex` / `RMSComplex` |
| --- | --- | --- | --- |
| **HMult（不加 Rescale）** | `20Q` / `106.00` | `1.0168e-10` / `1.1915e-11` (`1.0059e-10`) | `8.0097e-11 ~ 8.9781e-11` / `1.161e-11 ~ 1.169e-11` |
| **HMult + 1× Rescale** | `19Q` / `53.00` | `1.0184e-10` / `1.1916e-11` (`1.0075e-10`) | `1.9257e-10 ~ 1.9945e-10` / `5.052e-11 ~ 5.061e-11` |
| **普通 HRot1** | `20Q` / `53.00` | `1.0099e-10` / `1.9055e-11` (`9.1166e-11`) | `1.0578e-10 ~ 1.1484e-10` / `1.875e-11 ~ 1.888e-11` |

## 3. 可移植复现方法

脚本在临时目录中树外构建 Hi-FHE（基于 `../hi/build.py` 复制干净 `CKKS/src` 副本，不修改源码）和 OpenFHE（CMake `find_package(OpenFHE REQUIRED)`），并在退出时自动清理临时构建产物，不在仓库内留下任何二进制文件：

```bash
# 串行依次运行 Hi-FHE 与 OpenFHE（默认 OMP_NUM_THREADS=1 numactl --interleave=0,1 taskset -c 16）
bash CKKS/bench/n16/ops3/run_ops3.sh all

# 仅运行单库并保存日志
OUT_DIR=/path/to/out bash CKKS/bench/n16/ops3/run_ops3.sh hi
OUT_DIR=/path/to/out bash CKKS/bench/n16/ops3/run_ops3.sh openfhe
```

## 4. 文件说明

- `hi_ops3.cpp`：Hi-FHE 20Q 真实 `HMult`（不加/加 `Rescale`）与 `HRot1` 驱动源码
- `openfhe_ops3.cpp`：OpenFHE 1.0.4 20Q 真实 `HMult`（不加/加 `Rescale`）与 `HRot1` 驱动源码
- `CMakeLists.txt`：OpenFHE 驱动 CMake 构建脚本
- `run_ops3.sh`：双库树外构建与同核同 NUMA 串行复现脚本
- `results/hi_ops3.txt`、`results/openfhe_ops3.txt`：同核 CPU 16 串行实测原始日志
