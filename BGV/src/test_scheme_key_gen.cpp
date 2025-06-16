#include "test_scheme_key_gen.h"

TestSchemeKeyGen::TestSchemeKeyGen(Context &context) : Scheme(context)
{
    // 空构造函数，只初始化context，不生成任何密钥
}

void TestSchemeKeyGen::GenerateEncKey(SecretKey &secretKey)
{
    AddEncKey(secretKey);
}

void TestSchemeKeyGen::GenerateMultKey(SecretKey &secretKey)
{
    AddMultKey(secretKey);
}