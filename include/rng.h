#ifndef RNG_H
#define RNG_H

#include <stdint.h>
#include <stddef.h>

// 生成随机字节 (用于 KeyGen 的初始种子)
void randombytes(uint8_t *out, size_t outlen);

#endif