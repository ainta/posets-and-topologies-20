#pragma once
// Twin permutations and global permutations of the three maxima, adapted
// from the supplied three_maxima_layer.cpp. Their orbit sizes recover labels.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <vector>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
using U = uint32_t;
inline uint64_t fac[21];
inline int pc(U x) { return __builtin_popcount(x); }
// All permutations of the three colors, represented as a group of six.
struct Pattern {
  U I[3], bad, eq;
  uint64_t mult;
};
array<array<vector<Pattern>, 8>, 14> pattern_cache;
array<array<bool, 8>, 14> pattern_ready{};
array<array<int, 8>, 6> perm_color;
void init_color_perms() {
  array<int, 3> a{0, 1, 2};
  int j = 0;
  do {
    for (int S = 0; S < 8; ++S) {
      int T = 0;
      for (int i = 0; i < 3; ++i)
        if (S >> i & 1)
          T |= 1 << a[i];
      perm_color[j][S] = T;
    }
    ++j;
  } while (next_permutation(a.begin(), a.end()));
}
const vector<Pattern> &patterns(int t, int allow) {
  auto &v = pattern_cache[t][allow];
  if (pattern_ready[t][allow])
    return v;
  pattern_ready[t][allow] = true;
  array<int, 8> cnt{};
  vector<int> opts;
  for (int S = 1; S < 8; ++S)
    if (!(S & ~allow))
      opts.push_back(S);
  auto dfs = [&](auto &&self, int k, int start, U A, U B, U D) -> void {
    if (k == t) {
      uint64_t code = 0, den = 1;
      for (int S = 1; S < 8; ++S) {
        code |= uint64_t(cnt[S]) << (4 * (S - 1));
        den *= fac[cnt[S]];
      }
      U bad = 0, eq = 0;
      for (int j = 0; j < 6; ++j) {
        uint64_t x = 0;
        for (int S = 1; S < 8; ++S)
          x |= uint64_t(cnt[S]) << (4 * (perm_color[j][S] - 1));
        if (x < code)
          bad |= 1u << j;
        if (x == code)
          eq |= 1u << j;
      }
      v.push_back({{A, B, D}, bad, eq, fac[t] / den});
      return;
    }
    for (int i = start; i < (int)opts.size(); ++i) {
      int S = opts[i];
      U b = 1u << k;
      ++cnt[S];
      self(self, k + 1, i, A | ((S & 1) ? b : 0), B | ((S & 2) ? b : 0), D | ((S & 4) ? b : 0));
      --cnt[S];
    }
  };
  dfs(dfs, 0, 0, 0, 0, 0);
  return v;
}
struct Coloring {
  U A, B, D;
  uint64_t weight;
};
inline U deposit(U x, U mask) {
#ifdef __BMI2__
  return _pdep_u32(x, mask);
#else
  U y = 0;
  for (U b = 1; mask; mask &= mask - 1, b <<= 1)
    if (x & b)
      y |= mask & -mask;
  return y;
#endif
}
struct ColorEnumerator {
  int m;
  array<U, 20> pred{};
  vector<Coloring> colors;
  explicit ColorEnumerator(int size) : m(size) {}
  // Generate colored parent representatives modulo independent twin permutations
  // and the global S3 action. Weight each representative by its orbit size.
  void make_colorings() {
    array<U, 20> succ{}, cl{}, pr{};
    int nc = 0;
    U used = 0;
    for (int i = 0; i < m; ++i)
      for (U x = pred[i] ^ (1u << i); x; x &= x - 1)
        succ[__builtin_ctz(x)] |= 1u << i;
    for (int i = 0; i < m; ++i)
      if (!(used & (1u << i))) {
        U p = pred[i] ^ (1u << i), s = succ[i], mask = 1u << i;
        for (int j = i + 1; j < m; ++j)
          if (!(used & (1u << j)) && (pred[j] ^ (1u << j)) == p && succ[j] == s)
            mask |= 1u << j;
        cl[nc] = mask;
        pr[nc] = p;
        ++nc;
        used |= mask;
      }
    colors.clear();
    auto dfs = [&](auto &&self, int i, U A, U B, U D, U group, uint64_t weight) -> void {
      if (i == nc) {
        colors.push_back({A, B, D, weight});
        return;
      }
      U p = pr[i], mask = cl[i];
      int allow = (!(p & ~A) ? 1 : 0) | (!(p & ~B) ? 2 : 0) | (!(p & ~D) ? 4 : 0);
      if (!allow)
        return;
      for (const auto &q : patterns(pc(mask), allow)) {
        if (group & q.bad)
          continue;
        U g = group & q.eq;
        uint64_t mult = q.mult * pc(group) / pc(g);
        self(self, i + 1, A | deposit(q.I[0], mask), B | deposit(q.I[1], mask),
             D | deposit(q.I[2], mask), g, weight * mult);
      }
    };
    dfs(dfs, 0, 0, 0, 0, 63, 1);
  }
};
