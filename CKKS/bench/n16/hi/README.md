# Hi-FHE N16 满槽自举实验

[V2 分段计时与同密钥校验](V2.md) · [20Q 单核基础算子](#20q-单核基础算子)

在 Linux AArch64 上从仓库根目录运行。需 Python 3.8+、GNU patch、支持 C++17 和 OpenMP 的 GCC、NTL、GMP 和 taskset。构建目录必须尚不存在。两次测试串行执行，建议预留至少 45 GiB 可用内存，按机器情况调整核号。

```bash
set -eo pipefail
bench=CKKS/bench/n16/hi
out=$(mktemp -d)/build
python3 "$bench/build.py" "$out" -j 8
export OMP_NUM_THREADS=1
taskset -c 16 "$out/ordinary/n16" | tee "$out/ordinary.txt"
taskset -c 16 "$out/expanded/n16" | tee "$out/expanded.txt"
```

单独执行 `python3 CKKS/bench/n16/hi/build.py` 可仅检查参数。构建时脚本复制当前 `CKKS/src` 到两个独立目录，在副本内替换 N16 模数并应用补丁，按 `measured.sha256` 核验三个改动文件。V1 默认构建和源码保持原样。

## 20Q 单核基础算子

从仓库根目录用 Bash 执行。若已有 `v2.py --baseline` 构建目录，将 `old` 指向该目录并跳过构建。链接时排除含自举入口的 `v2_main.o`。

```bash
set -eo pipefail
bench=CKKS/bench/n16/hi
old=$(mktemp -d)/old
python3 -B "$bench/v2.py" --baseline "$old"
objects=()
for obj in "$old"/*.o; do
    if [[ ${obj##*/} != v2_main.o ]]; then objects+=("$obj"); fi
done
c++ -O3 -std=c++17 -fopenmp -I"$old/src" -I"$old/src/bootstrapping" \
    "$bench/v2_ops.cpp" "${objects[@]}" -L/usr/local/lib -lntl -lgmpxx -lgmp -o "$old/v2_ops"
OMP_NUM_THREADS=1 numactl --interleave=0,1 taskset -c 16 "$old/v2_ops" | tee "$old/v2_ops.log"
```

使用 24Q6P T14 上下文直接加密到 20Q。平方含重线性化，再重缩放一次至 19Q。左旋一槽预先生成密钥，分别计时返回副本和原地更新，两者均保留 20Q。各项预热一次、正式三次，报告中位数。解密在计时外，误差按全槽实部统计，另列反向旋转误差供核对方向。

## 配置和实现

- N = 65536，32768 个实槽，输入为 `(i % 10) / 10.0`，直接加密到 2Q。logp = 53，h = 64，σ = 3.2，预算 3 + 3，K = γ = 6，d = 4，输出 8Q。
- `moduli.txt` 依次保存对齐 OpenFHE 的 24Q、6P 和实验用 14T。普通路径使用前 12 个 T。两条路径分别检查所有 Q 前缀的 240 组分块、前缀积、累加位宽和 CRT 乘积界，保守界余量分别为 16.83 和 61.83 bit。
- `common.patch` 在无余层的编码首层补乘 1/28，N16 使用 1/32 和 32 的配对缩放，并释放临时缓冲。T12 使用 `direct.cpp`。T14 通过 `expanded.patch` 和 `expanded.inc` 将 C2S、S2C 的明文乘加留在 T 基，每组累加后再转回 PQ。预计算检查明文系数绝对值不超过 2^55，实测 378 个多项式的最大值为 3612218247074989。
- 实验仅用于单上下文、单线程 Linux 进程。T14 缓存以明文指针为键，生命周期与进程相同。内存回收和 fork 使用仅覆盖这里的满槽路径。

## 鲲鹏 920 实测

GCC 10.3.1，CPU 16，单线程。仅计时 `BootStrapping`。第 0 轮含懒生成旋转密钥，初始化、显式密钥生成、预计算、加解密均在计时外。预热后从父进程依次 fork 三次，复用相同输入和密钥，检查旋转密钥数不变。各轮耗时见 [T12 日志](results/ordinary.txt) 和 [T14 日志](results/expanded.txt)。

| 路径 | 首次 s | 热均值 s | 热中位数 s | 最大复误差 | RMSE | 热轮峰值 RSS KiB |
|---|---:|---:|---:|---:|---:|---:|
| T12 | 241.339030 | 144.984407 | 144.957892 | 0.00476820 | 0.000191955 | 34520160 |
| T14 | 239.306108 | 115.705920 | 115.624456 | 0.00479021 | 0.000192530 | 39664740 |

`online` 行依次记录轮次、秒数、全槽相对原始输入的最大绝对复误差、RMSE、输出 Q 数。`pre` 为输入密文解密误差，`post-pre` 为自举前后解密值之差。日志末行来自原测试的外部内存监控，复现程序直接报告各子进程峰值。

T14 热均值降低约 20.19%。两程序独立生成密钥。为隔离算法差异，`ext_main.cpp` 在 T14 参数下用同一密钥和输入另跑普通路径，不计入热均值。日志中 `ciphertext_equal=1 reference_ordinary=1` 表示两个密文分量共 1,048,576 个系数逐项相等。含该校验轮的峰值为 39727652 KiB。
