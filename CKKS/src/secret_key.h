#ifndef CKKS_SRC_SECRET_KEY_H_
#define CKKS_SRC_SECRET_KEY_H_

#include "common.h"
#include "context.h"

class SecretKey {
public:
    uint64_t *sx;

    explicit SecretKey(Context &context);

    // 拷贝构造函数
    SecretKey(const SecretKey &sk) = delete;
    SecretKey &operator = (const SecretKey &sk) = delete;
    // 移动构造函数
    SecretKey(SecretKey &&sk) = delete;
    SecretKey &operator = (SecretKey &&sk) = delete;
};


#endif
