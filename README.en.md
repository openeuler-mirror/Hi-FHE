# Hi-FHE

Hi-FHE is a fully homomorphic encryption (FHE) acceleration computing system based on the Kunpeng processor. The project implements classic FHE algorithms such as BFV, BGV, and CKKS on the domestic CPU chip Kunpeng. By integrating advanced acceleration solutions, the system significantly improves the operational efficiency of homomorphic computations. It also fully supports bootstrapping operations for both CKKS and BFV, further enhancing the depth and stability of encrypted computing.

### Fully Homomorphic Encryption (FHE)

Fully Homomorphic Encryption (FHE) is a cryptographic technique that enables arbitrary computations to be directly performed on encrypted data, with the results being decrypted to match those obtained from computations on plaintext. The core value lies in achieving "data usability without visibility"—users can outsource data processing to third parties without the need to trust them, making it particularly suitable for privacy-sensitive scenarios such as cloud computing, medical data sharing, and financial risk control.

#### CKKS

CKKS is an approximate computation Fully Homomorphic Encryption (FHE) scheme, proposed by Jung Hee Cheon, André Kim, Minki Hhan, and Jihoon Kim in 2017$^{[1]}$. The main characteristic of the CKKS scheme is its ability to perform approximate computations on floating-point numbers. In the CKKS scheme, plaintexts are treated as complex vectors, which are then transformed into polynomials through encoding techniques before being encrypted. The encrypted data supports homomorphic addition and multiplication operations, and the results, after decryption, are approximately equal to those obtained by performing the same operations directly on the plaintext.

#### BFV

The BFV scheme is a homomorphic encryption scheme based on ideal lattices $^{[2]}$. Its fundamental principle involves representing data as vectors and encrypting them within a polynomial ring. As a core approach in fully homomorphic encryption, BFV is built upon the Ring-Learning With Errors (RLWE) problem and serves as a key representative of second-generation fully homomorphic encryption schemes.

#### BGV

The BGV scheme$^{[3]}$ achieves multi-level homomorphic multiplication without bootstrapping through modulus switching and key switching techniques. Building upon the dimension-modulus reduction technique proposed in BV11, the BGV scheme introduces a modulus switching mechanism to dynamically control ciphertext noise growth, while incorporating key switching to enhance system scalability.

#### **Technical Details**

* Key-Switching: Key-switching is a core operation in the CKKS scheme, accounting for over 70% of the computational time in ciphertext-ciphertext multiplication, ciphertext rotation, bootstrapping, and other fully homomorphic encryption-based computation tasks. In this project, the CKKS implementation adopts the latest third-generation key switching algorithm$^{[4]}$ to significantly improve the operational efficiency of ciphertext multiplication and related operations.
* CKKS Bootstrapping: The CKKS scheme aims to increase the ciphertext modulus by performing four key operations on the ciphertext: ModRaise, CoeffToSlot $^{[5]}$, EvalMod$^{[6]}$ and SlotToCoeff. These steps refresh the noise while preserving the homomorphic properties of the ciphertext.
* BFV Bootstrapping: The BFV bootstrapping scheme is fundamentally a noise-refreshing technique that re-encrypts the ciphertext, enabling decryption operations to be performed while the data remains encrypted. This allows subsequent computations to continue seamlessly. Its core mechanism involves using the private key to "reset" the noise in the current ciphertext—effectively restoring the ciphertext to its initial, controllable noise state while preserving the computation result. This enables unlimited-depth fully homomorphic computations$^{[7]}$ $^{[8]}$.


### **Dependency Installation**

1. NTL (Number Theory Library)
   Dependencies：

    * GMP (GNU Multiple Precision Arithmetic Library)
    * C++ Compiler。

   Version：11.5.1

   Installation Steps：

     1. tar -xvf ntl-11.5.1.tar.gz
     2. cd ntl-11.5.1/src
     3. ./configure NTL_GMP_LIP=on
     4. make
     5. sudo make install

2. GMP (GNU Multiple Precision Arithmetic Library)
   Dependencies：

    * C Compiler（e.g. GCC）
    * GNU Make：for Compiling and Installing GMP

   Version:6.2.1

   Installation Steps:

     1. tar -xf gmp-6.2.1.tar.xz
     2. cd gmp-6.2.1
     3. ./configure
     4. make
     5. sudo make install

### **Build & Test**

* BFV Test Execution (in the BFV directory):
    * cd build
    * cmake ..
    * make -j
    * numactl -C0,2,4,6,8,10,12,14,16,18,20,22,24,26,28,30 ./BFV
* BGV Test Execution (in the BGV directory):
    * cd build
    * cmake ..
    * make -j
    * numactl -C0,2,4,6,8,10,12,14,16,18,20,22,24,26,28,30 ./BGV
* CKKS Test Execution (in the CKKS directory):
    * cd build
    * cmake ..
    * make -j
    * numactl -C0,2,4,6,8,10,12,14,16,18,20,22,24,26,28,30 ./CKKS

### **References**

[1] [Homomorphic Encryption for Arithmetic of Approximate Numbers](https://eprint.iacr.org/2016/421)

[2] [An Improved RNS Variant of the BFV Homomorphic Encryption Scheme](https://eprint.iacr.org/2018/117)

[3] [Fully Homomorphic Encryption without Bootstrapping](https://eprint.iacr.org/2011/277)

[4] [Accelerating HE Operations from Key Decomposition Technique](https://eprint.iacr.org/2023/413)

[5] [Efficient Bootstrapping for Approximate Homomorphic Encryption with Non-Sparse Keys](https://eprint.iacr.org/2020/1203)

[6] [Improved Bootstrapping for Approximate Homomorphic Encryption](https://eprint.iacr.org/2018/1043)

[7] [Homomorphic Lower Digits Removal and Improved FHE Bootstrapping](https://eprint.iacr.org/2018/067)

[8] [Homomorphic polynomial evaluation using Galois structure and applications to BFV bootstrapping](https://eprint.iacr.org/2023/1304)



### Developers

Joint development by Huazhong University of Science and Technology's HustCryptoLab (HUST Cryptography and Intelligent Security Laboratory) and Huawei Computing Product Line's Security Technology Lab. Detailed contributor list:

HustCryptoLab：Peng Xu (Instructor), Zhaojun Lu (Instructor), Wei Wang (Instructor), Yifan Yang, Jian Wu, Huikang Peng, Yanzhe Shen, Xingyu Guo, Qidong Chen, Zhiwei Yao
