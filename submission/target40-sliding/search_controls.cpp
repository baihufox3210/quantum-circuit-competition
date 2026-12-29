#include <algorithm>
// Enumerate first-control parities and test whether the resulting map has a
// kernel.
#include <bit>
#include <cstdint>
using Mask = unsigned __int128;
extern "C" uint64_t findx(int n, const Mask *m, uint64_t seed, unsigned limit) {
  Mask table[8][256][64] = {};
  for (int i = 0; i < n; i += 8)
    for (int v = 1; v < (1 << std::min(8, n - i)); ++v)
      for (int j = 0; j < n; ++j)
        table[i / 8][v][j] =
            table[i / 8][v & (v - 1)][j] ^ m[(i + __builtin_ctz(v)) * n + j];
  Mask basis[128] = {}, col[64];
  int stamp[128] = {};
  for (unsigned it = 1; it <= limit; ++it) {
    seed ^= seed << 13;
    seed ^= seed >> 7;
    seed ^= seed << 17;
    uint64_t x = seed & ((1ULL << n) - 2);
    if (!x)
      continue;
    int p = 63 - __builtin_clzll(x);
    for (int j = 0; j < n; ++j)
      col[j] = table[0][x & 255][j];
    for (int i = 8; i < n; i += 8) {
      auto *b = table[i / 8][(x >> i) & 255];
      for (int j = 0; j < n; ++j)
        col[j] ^= b[j];
    }
    for (int j = 1; j < n; ++j)
      if (j != p) {
        Mask a = col[j];
        while (a) {
          int k = uint64_t(a >> 64) ? 127 - __builtin_clzll(a >> 64)
                                    : 63 - __builtin_clzll(a);
          if (stamp[k] != (int)it) {
            stamp[k] = it;
            basis[k] = a;
            break;
          }
          a ^= basis[k];
        }
        if (!a)
          return x;
      }
  }
  return 0;
}
