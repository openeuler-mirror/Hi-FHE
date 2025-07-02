# Hi-FHE

Hi-FHE为基于鲲鹏处理器的FHE加速计算系统。本项目在国产CPU芯片鲲鹏上实现经典的BFV、BGV、CKKS全同态算法，通过集成先进的加速方案，系统显著提升了同态操作的运行效率，并完整支持CKKS和BFV的自举（Bootstrapping）操作，进一步扩展了加密计算的深度和稳定性。

### 全同态加密

全同态加密（FHE）是一种密码学技术，允许对加密数据直接进行任意计算，结果解密后与明文计算完全一致。其核心价值在于实现“数据可用不可见”——用户无需信任第三方即可外包数据处理，尤其适用于云计算、医疗数据共享、金融风控等隐私敏感场景。

#### CKKS

CKKS是一种近似计算同态加密算法，由Jung Hee Cheon、André Kim、Minki Hhan和Jihoon Kim于2017年 $^{[1]}$提出。CKKS方案的主要特点是其可以处理浮点数的近似计算。在CKKS方案中，明文被视为复数向量，通过编码技术将其转换为多项式，然后进行加密。加密后的数据可以进行同态加法和乘法运算等运算，运算结果在解密后与对明文直接进行运算的结果近似相等。

#### BFV

BFV方案是一种基于理想格的同态加密方案$^{[2]}$。该方案的基本原理是将数据表示为向量，并在多项式环上进行加密。BFV是全同态加密中的一种核心方案，基于Ring-Learning With Errors (RLWE)问题，是第二代全同态加密中的重要代表。

#### BGV

BGV方案$^{[3]}$通过模交换与密钥交换技术实现了无需Bootstrapping的多层同态乘法运算。该方案在BV11的维度-模约减技术基础上进行优化，提出模交换机制来动态控制密文噪声增长，同时结合密钥交换技术提升系统扩展性。



#### 技术细节

* 密钥切换：密钥切换是CKKS方案中的一个核心操作，在密文-密文乘法、密文旋转、自举以及基于全同态加密的计算任务中占据70%以上的时间，本项目CKKS采用最新的第三代密钥切换算法$^{[4]}$来提升密文乘法等操作的运行效率。

* CKKS自举：CKKS方案旨在提升密文的模数，其通过扩模、同态解码$^{[5]}$、同态取模$^{[6]}$和同态编码四个步骤在密文上进行操作，以刷新噪声并保持同态性质。

* BFV自举：BFV自举方案本质是一种通过重新加密密文来刷新噪声的技术，允许在加密状态下执行解密操作，从而延续后续计算。其核心是用私钥对当前密文的噪声进行“重置”，使密文在保留计算结果的同时，噪声恢复到初始可控状态，支持无限层数的全同态运算$^{[7]}$ $^{[8]}$。


### 依赖安装

1. NTL (Number Theory Library)
   依赖：

    * GMP (GNU Multiple Precision Arithmetic Library)
    * C++ 编译器

   版本：11.5.1

   安装步骤：

     1. tar -xvf ntl-11.5.1.tar.gz
     2. cd ntl-11.5.1/src
     3. ./configure NTL_GMP_LIP=on
     4. make
     5. sudo make install

2. GMP (GNU Multiple Precision Arithmetic Library)
   依赖：

    * C 编译器（如 GCC）
    * GNU Make：用于编译和安装 GMP

   版本：6.2.1

   安装步骤：

     1. tar -xf gmp-6.2.1.tar.xz
     2. cd gmp-6.2.1
     3. ./configure
     4. make
     5. sudo make install

### 构建&测试方法

* BFV运行测试（在BFV目录下）：
    * cd build
    * cmake ..
    * make -j
    * numactl -C0,2,4,6,8,10,12,14,16,18,20,22,24,26,28,30 ./BFV
* BGV运行测试（在BGV目录下）：
    * cd build
    * cmake ..
    * make -j
    * numactl -C0,2,4,6,8,10,12,14,16,18,20,22,24,26,28,30 ./BGV
* CKKS运行测试（在CKKS目录下）：
    * cd build
    * cmake ..
    * make -j
    * numactl -C0,2,4,6,8,10,12,14,16,18,20,22,24,26,28,30 ./CKKS

### 参考文献

[1] [Homomorphic Encryption for Arithmetic of Approximate Numbers](https://eprint.iacr.org/2016/421)

[2] [An Improved RNS Variant of the BFV Homomorphic Encryption Scheme](https://eprint.iacr.org/2018/117)

[3] [Fully Homomorphic Encryption without Bootstrapping](https://eprint.iacr.org/2011/277)

[4] [Accelerating HE Operations from Key Decomposition Technique](https://eprint.iacr.org/2023/413)

[5] [Efficient Bootstrapping for Approximate Homomorphic Encryption with Non-Sparse Keys](https://eprint.iacr.org/2020/1203)

[6] [Improved Bootstrapping for Approximate Homomorphic Encryption](https://eprint.iacr.org/2018/1043)

[7] [Homomorphic Lower Digits Removal and Improved FHE Bootstrapping](https://eprint.iacr.org/2018/067)

[8] [Homomorphic polynomial evaluation using Galois structure and applications to BFV bootstrapping](https://eprint.iacr.org/2023/1304)

### 开发者

华中科技大学密码与智能安全实验室HustCryptoLab和华为计算产品线安全技术Lab联合开发，详细名单：

华中科技大学密码与智能安全实验室（HustCryptoLab）：徐鹏（指导老师），鲁赵骏（指导老师），王蔚（指导老师），杨一帆，吴健，彭惠康，申延哲，郭星宇，陈启东，要智伟
