#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <vector>
namespace split_rank {
using Mask = uint32_t;
// Intermediate inclusion-exclusion is evaluated modulo 2^128. The positive
// answer for m+a+b<=17, a,b<=5 is at most (7*2^m)^(a+b)*2^(a*b)<2^124.
using Wide = __uint128_t;
static constexpr unsigned fac[] = {1, 1, 2, 6, 24, 120};
static uint64_t choose_count(int n, int k) {
  if (!n && k)
    return 0;
  __uint128_t x = 1;
  for (int i = 1; i <= k; i++)
    x = x * (n + i - 1) / i;
  return uint64_t(x);
}
struct Packed {
  std::vector<Mask> l, r;
  Mask nleft, nright, full;
  int a, b;
  bool adjacent;
};
static inline Wide raised(uint32_t v, int p) {
  uint64_t v2 = uint64_t(v) * v;
  switch (p) {
  case 1:
    return v;
  case 2:
    return v2;
  case 3:
    return v2 * Wide(v);
  case 4:
    return Wide(v2) * v2;
  case 5:
    return Wide(v2) * v2 * v;
  }
  throw std::runtime_error("power");
}
struct Prefix {
  const std::vector<Mask> &types;
  const std::vector<uint32_t> &table;
  int power;
  bool subtract_empty;
  std::vector<Mask> unions;
  std::vector<uint16_t> pair, single;
  Prefix(const std::vector<Mask> &t, const std::vector<uint32_t> &f, int p,
         bool minus)
      : types(t), table(f), power(p), subtract_empty(minus) {
    const size_t n = t.size();
    std::vector<int> ids(f.size(), -1);
    auto intern = [&](Mask k) {
      if (ids[k] < 0) {
        ids[k] = int(unions.size());
        unions.push_back(k);
      }
      return uint16_t(ids[k]);
    };
    single.resize(n);
    pair.reserve(n * (n + 1) / 2);
    for (size_t i = 0; i < n; i++) {
      single[i] = intern(t[i]);
      for (size_t j = i; j < n; j++)
        pair.push_back(intern(t[i] | t[j]));
    }
  }
  size_t offset(size_t i, size_t n) const { return i * n - i * (i - 1) / 2; }
  // The last two sorted indices use one shared table of pair unions.
  // A window of fixed prefixes can be sampled with a known inclusion
  // probability.
  Wide pair_sum(const std::array<int, 5> &prefix, int len, int d,
                Mask forbidden, Mask must_cover, uint32_t removed,
                std::vector<uint32_t> &fxy) const {
    int n = types.size(), first = len ? prefix[len - 1] : 0;
    std::array<Mask, 32> u{};
    Mask prefix_union = 0;
    unsigned denom0 = 1, run0 = 0;
    for (int z = 0; z < len; z++) {
      if (types[prefix[z]] & forbidden)
        return 0;
      Mask x = types[prefix[z]];
      prefix_union |= x;
      for (int s = 0; s < (1 << z); s++)
        u[s + (1 << z)] = u[s] | x;
      run0 = z && prefix[z - 1] == prefix[z] ? run0 + 1 : 1;
      denom0 *= run0;
    }
    const Mask outstanding = must_cover & ~prefix_union;
    auto summed = [&](Mask m) {
      uint32_t v = 0;
      for (int s = 0; s < (1 << len); s++)
        v += table[m | u[s]];
      return v;
    };
    const uint32_t base = summed(0) - removed;
    for (size_t k = 0; k < unions.size(); k++)
      fxy[k] = summed(unions[k]);
    Wide result = 0;
    for (int i = first; i < n; i++) {
      if (types[i] & forbidden)
        continue;
      unsigned irun = len && i == first ? run0 + 1 : 1, denom = denom0 * irun;
      const auto x = fxy[single[i]], xp = base + x;
      const Mask need = outstanding & ~types[i];
      size_t off = offset(i, n);
      if (!need)
        result +=
            Wide(fac[d] / (denom * (irun + 1))) * raised(xp + 2 * x, power);
      Wide sum = 0;
      for (int j = i + 1; j < n; j++) {
        if ((types[j] & forbidden) || (need & ~types[j]))
          continue;
        sum += raised(xp + fxy[single[j]] + fxy[pair[off + j - i]], power);
      }
      result += Wide(fac[d] / denom) * sum;
    }
    return result;
  }
};
static void zeta(std::vector<uint32_t> &t) {
  for (size_t bit = 1; bit < t.size(); bit *= 2)
    for (size_t i = 0; i < t.size(); i += bit * 2)
      for (size_t j = 0; j < bit; j++)
        t[i + j] += t[i + j + bit];
}
static long double term_cost(int n, int d, int query, int full) {
  if (n == 0)
    return 0;
  if (d < 2)
    return 1 + n;
  // Table preparation and work for distinct prefixes.
  return choose_count(n, d) +
         choose_count(n, d - 2) * std::min<double>(1.0 * n * n, full + 1) *
             (1 << (d - 2)) +
         .5L * n * n + query;
}
static long double work_estimate(const Packed &z, bool left) {
  const auto &ch = left ? z.l : z.r;
  const auto &q = left ? z.r : z.l;
  int d = left ? z.a : z.b;
  const Mask ie = left ? z.nright : z.nleft;
  long double total = 0;
  for (Mask v = ie;; v = (v - 1) & ie) {
    // Adjacent upper enumeration can discard excluded upper types first.
    int n = ch.size();
    if (z.adjacent && !left && v) {
      throw std::runtime_error("unexpected outer mask");
    }
    total += term_cost(n, d, q.size(), z.full);
    if (!v)
      break;
  }
  if (z.adjacent && !left) {
    total = 0;
    for (Mask v = z.nright;; v = (v - 1) & z.nright) {
      int n = 0;
      for (Mask x : ch)
        n += ((x & v) == v);
      total += term_cost(n, d, q.size(), z.full);
      if (!v)
        break;
    }
  }
  return total;
}
// Sum an entire moment, or estimate it over a uniform sample of prefixes.
// Only exact() exposes integer counts. Timed samples measure work only.
template <class Select>
static Wide run_moment(const std::vector<Mask> &ch,
                       const std::vector<uint32_t> &table, int d, int p,
                       uint32_t removed, Mask cover, Select &select) {
  if (d == 0)
    return cover ? 0 : raised(table[0] - removed, p);
  if (ch.empty())
    return 0;
  if (d == 1) {
    Wide out = 0;
    for (Mask x : ch)
      if (!(cover & ~x))
        out += raised(table[0] + table[x] - removed, p);
    return out;
  }
  Prefix h(ch, table, p, removed != 0);
  const uint64_t n = ch.size();
  std::vector<uint32_t> scratch(h.unions.size());
  std::array<int, 5> indices{};
  Wide sum = 0;
  select(n, d - 2, [&](const std::array<int, 5> &v) {
    sum += h.pair_sum(v, d - 2, d, 0, cover, removed, scratch);
  });
  return sum;
}
struct All {
  template <class F> void operator()(int n, int k, F &&f) {
    std::array<int, 5> v{};
    auto each = [&](auto &&self, int pos, int first) -> void {
      if (pos == k) {
        f(v);
        return;
      }
      for (int i = first; i < n; i++) {
        v[pos] = i;
        self(self, pos + 1, i);
      }
    };
    each(each, 0, 0);
  }
};
static Wide exact(const Packed &z, bool left) {
  const auto &chosen = left ? z.l : z.r;
  const auto &query = left ? z.r : z.l;
  int d = left ? z.a : z.b, p = left ? z.b : z.a;
  std::vector<uint32_t> f(z.full + 1), adjust(z.full + 1);
  std::vector<Mask> ch;
  for (Mask x : query)
    ++f[left ? x : (z.full ^ x)];
  zeta(f);
  All all;
  Wide total = 0;
  if (z.adjacent && !left) {
    for (Mask v = z.nright;; v = (v - 1) & z.nright) {
      ch.clear();
      for (Mask x : chosen)
        if ((v & x) == v)
          ch.push_back(z.full ^ x);
      Wide partial = 0;
      const uint32_t n = ch.size();
      for (int t = 0; t <= d; t++) {
        Wide c = fac[d] / (fac[t] * fac[d - t]);
        for (int j = t; j < d; j++)
          c *= n;
        if ((d - t) & 1)
          c = -c;
        partial += c * run_moment(ch, f, t, p, 0, 0, all);
      }
      total += __builtin_parity(v) ? -partial : partial;
      if (!v)
        break;
    }
  } else {
    for (Mask x : chosen)
      ch.push_back(left ? x : (z.full ^ x));
    Mask m = left ? z.nright : z.nleft, cover = left ? z.nleft : z.nright;
    for (Mask v = m;; v = (v - 1) & m) {
      if (v)
        for (Mask i = 0; i <= z.full; i++)
          adjust[i] = f[i | v];
      const auto &cur = v ? adjust : f;
      Wide s = cur[0] ? run_moment(ch, cur, d, p, z.adjacent ? cur[0] : 0,
                                   cover, all)
                      : 0;
      total += __builtin_parity(v) ? -s : s;
      if (!v)
        break;
    }
  }
  return total;
}
} // namespace split_rank
