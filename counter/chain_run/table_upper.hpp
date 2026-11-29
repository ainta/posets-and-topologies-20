#pragma once
#include "kernel.hpp"
namespace split_rank {
// F(t) counts lower placements contained in t. An excluded coverage mask v
// changes every lookup F(t) to F(t & ~v), including the empty upper subset.
struct CompactBits {
  const uint8_t *low, *high;
  int shift;
  explicit CompactBits(Mask mask) {
    static const auto lut = []() {
      std::array<std::array<uint8_t, 256>, 256> v{};
      for (unsigned m = 1; m < 256; ++m) {
        unsigned bit = m & -m, rest = m ^ bit;
        for (unsigned x = 0; x < 256; ++x)
          v[m][x] = 2 * v[rest][x] + bool(x & bit);
      }
      return v;
    }();
    low = lut[mask & 255].data();
    high = lut[mask >> 8].data();
    shift = __builtin_popcount(mask & 255);
  }
  Mask operator()(Mask x) const {
    return low[x & 255] | (Mask(high[x >> 8]) << shift);
  }
};
template <int A, int B> static Wide table_upper_moment(const Packed &z) {
  if (z.r.empty() || z.l.empty())
    return 0;
  size_t nr = z.r.size();
  Mask low_union = 0;
  for (Mask x : z.l)
    low_union |= x;
  Mask common = z.full, possible = 0;
  for (Mask x : z.r) {
    common &= x;
    possible |= x;
  }
  Mask active = ((possible ^ common) & low_union) | z.nleft;
  CompactBits compact(active), cover_bits(z.nleft);
  std::vector<uint32_t> f(1u << __builtin_popcount(active)),
      coverage(1u << __builtin_popcount(z.nleft));
  for (Mask x : z.l) {
    if (!(x & ~possible))
      ++f[compact(x)];
    ++coverage[cover_bits(x)];
  }
  for (size_t bit = 1; bit < coverage.size(); bit *= 2)
    for (size_t i = 0; i < coverage.size(); i += bit * 2)
      for (size_t j = 0; j < bit; ++j)
        coverage[i + bit + j] += coverage[i + j];
  for (size_t bit = 1; bit < f.size(); bit *= 2)
    for (size_t i = 0; i < f.size(); i += bit * 2)
      for (size_t j = 0; j < bit; ++j)
        f[i + bit + j] += f[i + j];
  const size_t power_max = (1u << B) * z.l.size();
  bool use_powers = power_max <= 65536 &&
                    raised(power_max, A) <= Wide(UINT64_MAX) &&
                    nr * nr * (B == 3 ? nr : 1) >= power_max;
  std::vector<uint64_t> powers;
  if (use_powers) {
    powers.resize(power_max + 1);
    for (size_t i = 0; i <= power_max; ++i)
      powers[i] = uint64_t(raised(i, A));
  }
  auto pow_count = [&](uint32_t v) -> Wide {
    return use_powers ? Wide(powers[v]) : raised(v, A);
  };
  std::vector<Mask> types(nr), original(nr);
  for (size_t i = 0; i < nr; ++i)
    original[i] = compact(z.r[i]);
  std::vector<uint32_t> single(nr), pair(B == 3 ? nr * nr : 0);
  std::vector<Wide> unary(nr), binary(B == 3 && z.adjacent ? nr * nr : 0);
  Wide total = 0;
  for (Mask missing = z.nleft;; missing = (missing - 1) & z.nleft) {
    const uint32_t q = coverage[(coverage.size() - 1) ^ cover_bits(missing)];
    Mask keep = ~compact(missing);
    for (size_t i = 0; i < nr; ++i) {
      types[i] = original[i] & keep;
      single[i] = f[types[i]];
      if (B == 1 || z.adjacent)
        unary[i] = pow_count(q + single[i]);
    }
    if constexpr (B == 3) {
      for (size_t i = 0; i < nr; ++i)
        for (size_t j = i; j < nr; ++j) {
          auto both = f[types[i] & types[j]];
          pair[i * nr + j] = both;
          if (z.adjacent)
            binary[i * nr + j] = pow_count(q + single[i] + single[j] + both);
        }
    }
    const Wide empty = pow_count(q);
    Wide sum = 0;
    bool terminal_adj = z.adjacent && !z.nright;
    if (terminal_adj && B >= 2) {
      Wide m1 = 0;
      for (Wide v : unary)
        m1 += v;
      if (B == 2)
        sum = Wide(nr) * nr * empty - 2 * Wide(nr) * m1;
      if (B == 3) {
        Wide m2 = 0;
        for (size_t i = 0; i < nr; ++i)
          for (size_t j = i; j < nr; ++j)
            m2 += (i == j ? 1 : 2) * binary[i * nr + j];
        sum = -Wide(nr) * nr * nr * empty + 3 * Wide(nr) * nr * m1 -
              3 * Wide(nr) * m2;
      }
    }
    for (size_t i = 0; i < nr; ++i) {
      Mask need = z.r[i] & z.nright;
      if constexpr (B == 1) {
        if (!need)
          sum += unary[i] - (z.adjacent ? empty : 0);
      } else {
        for (size_t j = i; j < nr; ++j) {
          Mask ij = types[i] & types[j], need2 = need & z.r[j];
          if constexpr (B == 2) {
            if (need2)
              continue;
            Wide ways = pow_count(q + single[i] + single[j] + f[ij]);
            if (z.adjacent && !terminal_adj)
              ways += empty - unary[i] - unary[j];
            sum += (i == j ? 1 : 2) * ways;
          } else {
            auto first = q + single[i] + single[j] + pair[i * nr + j];
            Wide base = z.adjacent
                            ? unary[i] + unary[j] - binary[i * nr + j] - empty
                            : 0;
            for (size_t k = j; k < nr; ++k) {
              if (need2 & z.r[k])
                continue;
              Wide ways = pow_count(first + single[k] + pair[i * nr + k] +
                                    pair[j * nr + k] + f[ij & types[k]]);
              if (z.adjacent && !terminal_adj)
                ways +=
                    base + unary[k] - binary[i * nr + k] - binary[j * nr + k];
              int mult = (i == k) ? 1 : (i == j || j == k) ? 3 : 6;
              sum += mult * ways;
            }
          }
        }
      }
    }
    total += __builtin_parity(missing) ? -sum : sum;
    if (!missing)
      break;
  }
  return total;
}
template <int A> static Wide table_upper_width(const Packed &z) {
  switch (z.b) {
  case 1:
    return table_upper_moment<A, 1>(z);
  case 2:
    return table_upper_moment<A, 2>(z);
  case 3:
    return table_upper_moment<A, 3>(z);
  default:
    throw std::logic_error("upper width outside 1..3");
  }
}
static Wide table_upper(const Packed &z) {
  switch (z.a) {
  case 1:
    return table_upper_width<1>(z);
  case 2:
    return table_upper_width<2>(z);
  case 3:
    return table_upper_width<3>(z);
  case 4:
    return table_upper_width<4>(z);
  case 5:
    return table_upper_width<5>(z);
  default:
    throw std::logic_error("lower width outside 1..5");
  }
}
} // namespace split_rank
