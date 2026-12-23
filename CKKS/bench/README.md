# CKKS V1 鲲鹏自举基准

基线为 d49ebe4。Kunpeng 920 双路 64 核，openEuler 22.03，Linux 5.10.0-153.56.0.134.oe2203sp2.aarch64，CMake 3.22，/usr/bin/c++ 10.3.1，-fopenmp -O3 -std=c++17。单线程，在线计时固定 CPU 16，独立 perf 采样固定 CPU 48，NTT 微基准固定 CPU 18。采样和计时可在两路 CPU 同时运行。

## 自举耗时与全槽误差

每行按调用次数统计耗时中位数。每次解密均检查 2,048 个槽，误差列给出各次调用的最小值至最大值。原始记录见 `results/*.online`。

| 版本与阶段 | 次数 | 中位耗时（秒） | 最大绝对误差 | 均方根误差（RMSE） |
| --- | ---: | ---: | ---: | ---: |
| 原版 b | 2 | 25.811 | 0.2753–0.3825 | 0.06153–0.06166 |
| 仅优化 NTT 的 o | 2 | 23.939 | 0.2129–0.2777 | 0.06082–0.06135 |
| 预热对照 warm-b | 3 | 7.270 | 0.3413 | 0.06204 |
| 预热对照 warm-o | 3 | 7.290 | 0.2439 | 0.06227 |
| V1 首次调用 | 3 | 17.534 | 0.2932–0.3741 | 0.06061–0.06124 |
| V1 复用密钥 | 9 | 5.970 | 0.2932–0.3741 | 0.06061–0.06124 |

预热后，V1 相对 warm-b 的自举耗时下降 **17.9%**。单独优化 NTT 在预热后未见提速。与原版每次重新生成旋转密钥相比，V1 首次调用耗时下降 32.1%，后续复用时下降 76.9%。

b 和 o 的运行顺序为 b1、o1、o2、b2。两个 warm 组各在一个进程中计时三次。V1 在三个进程中各测四次，第 0 轮为首次调用，第 1 至 3 轮复用密钥。同一进程的多轮使用同一份源密文，误差相同，不能当作独立密钥样本。

**抢核与复跑。** `r.online` 第 3 轮和 `r2.online` 第 0 轮曾短暂争用 CPU 16，分别耗时 9.302 秒和 20.861 秒。表中保留这两条记录。`r3.online` 为独立复跑，首次耗时 17.534 秒，复用三轮分别耗时 5.952、5.970、5.952 秒。`reuse.sh` 现已串行运行这三个计时进程。

## API 使用限制

- `Scheme::AddLeftRotKey` 与 `Scheme::GetOrCreateLeftRotKey` 均要求传入构造该 Scheme 时的同一 SecretKey 对象。传入其他对象会抛出 `std::invalid_argument`。请保持密钥内容不变，并保证密钥和 Context 的生命周期覆盖 Scheme。
- `GetOrCreateLeftRotKey` 返回缓存中 SwitchKey 的常量引用。插入其他索引不会使引用失效。不得在使用期间擦除、替换或清空公开的 `leftRotKeyMap`，也不得在 Scheme 销毁后继续使用引用。
- 互斥锁保护旋转密钥的查找与生成。共享 Context 的计算临时区仍会被写入，请勿在同一个 Context 上并发执行完整自举。

## 复现

在包含修改的 Linux 工作树根目录执行。每次使用全新临时目录。b 为基线，o 只替换 context.cpp，r 包含所有改动。运行脚本需要 GNU ld、perf FIFO 控制和项目已有依赖。

~~~bash
set -e
w=$(mktemp -d)
git archive d49ebe4 CKKS | tar -x -C "$w"
mv "$w/CKKS" "$w/base"
cp -r "$w/base" "$w/opt"
cp CKKS/src/context.cpp "$w/opt/src/"
cp -r CKKS "$w/reuse"
cp CKKS/bench/*.{sh,cpp} "$w/"
cd "$w"
sed -i 's/\r$//' *.sh
export OMP_NUM_THREADS=1
for pair in base:b opt:o reuse:r; do
    cmake -S "${pair%:*}" -B "${pair#*:}"
    cmake --build "${pair#*:}" -j12
done
for d in b o; do
    taskset -c 16 perf record -o "$d.full" ./"$d"/CKKS > "$d.full.log"
    perf report -i "$d.full" --stdio --no-children --percent-limit 1
done
bash run.sh
bash boot.sh
mkdir warm
(cd warm && ln -s ../base ../boot.cpp . && for d in b o; do
    mkdir "$d"
    ln -s "../../$d/CMakeFiles" "../../$d/libmaintest.a" "$d/"
done && bash ../boot.sh warm)
bash reuse.sh
~~~

## 计量与正确性

boot.cpp 使用 Examples::TestBootStrapping 的默认 logN=12、2048 个槽和 (i % 10)/10 消息。计时仅含 BootStrapping，输入为剩余两层密文的深拷贝，输出为 12 层。排除上下文、初始密钥、矩阵预计算、加解密与输入准备。每个进程独立生成随机密钥，进程内复用同一源密文。所有槽计算复数绝对误差，非有限值会中止。results/*.online 的 online 行依次为轮次、秒、最大绝对误差、均方根误差、输出层数。原始算法本身存在较大的近似误差，未设额外精度阈值，不能据此推断不同密钥间逐槽等价。

基线会在自举内部反复调用 AddLeftRotKey。warm 组用 GNU ld 测试包装器在预热后跳过已有索引，计时期若生成新密钥即中止。它隔离了可复用密钥的开销。正式版本直接从同一 Scheme 的映射读取，首次缺失才生成。每次从空映射生成 53 个索引。缓存锁只覆盖查找和生成，映射插入不使引用失效。密钥对象及其内容需在 Scheme 生命周期保持有效且不变。不要外部修改公开映射。共享 Context 含临时数组，不支持并发执行整次自举。keys.cpp 测四线程同索引复用、错误密钥拒绝及插入后引用稳定性。

## 热点与访存

完整程序 cycles 中 TiNTTAndEqual 从 17.03% 降至 12.92%（base.report 与 final.report，后者为仅 NTT 版）。单独自举 cycles:u 中从 22.03% 降至 17.38%（profile-clean-*.report）。T 域 Shoup 蝶形保留 [0,4q) 中间值，最后统一约减。现有 T 素数满足 4q 不溢出，超范围抛出异常。输入为规范剩余。

预热后基线 InnerProduct 占 16.34%，TiINTTAndEqual 占 12.27%（warm-b.report）。EvalFastRotationExt 过去会重复生成同索引密钥，map.insert 保留旧值，还会按值复制 SwitchKey 和两个嵌套向量。改用常量引用，并去掉两次随即被覆盖的数组分配。r.report 仅采第二次调用，InnerProduct 占 19.35%，TiINTTAndEqual 占 14.58%。占比随总耗时变化，未测硬件缓存未命中率。

run.sh 按 b1、o1、o2、b2 顺序运行。每进程预热一轮再记录九轮，每轮 40 次五模数 TNTTAndEqual。CSV 记录轮次、每个单模数变换的微秒数和校验值。logN15QP881 中位数从 685.6095 降至 559.708 微秒，耗时下降 18.36%，每轮校验值一致。四套参数、每个 T 素数、六种输入均逐系数匹配独立 128 位取模参考，并通过逆变换还原。
