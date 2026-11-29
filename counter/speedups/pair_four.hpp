// Four lower and four upper points. Masks on the upper-enumeration path
// are complemented so that the same union operation serves both directions.
#pragma once
namespace {
using FourWide = __int128_t;
static uint64_t fourth(uint32_t s) {
  uint64_t square = uint64_t(s) * s;
  return square * square;
}
struct FourMoments {
  const std::vector<uint32_t> &types;
  const std::vector<uint32_t> &f;
  uint32_t remove_empty;
  FourWide value[5]{};
  FourMoments(const std::vector<uint32_t> &choices,
              const std::vector<uint32_t> &table, bool include_empty,
              bool all_orders)
      : types(choices), f(table), remove_empty(include_empty ? 0 : f[0]) {
    const int n = types.size();
    if (all_orders)
      value[0] = fourth(f[0]);
    if (n == 0)
      return;
    const int size = f.size();
    std::vector<int> index(size, -1);
    std::vector<uint32_t> keys;
    auto intern = [&](uint32_t k) {
      if (index[k] < 0) {
        index[k] = keys.size();
        keys.push_back(k);
      }
      return index[k];
    };
    std::vector<int> singles(n);
    std::vector<uint16_t> pairs(size_t(n) * (n + 1) / 2);
    for (int k = 0; k < n; ++k) {
      singles[k] = intern(types[k]);
      for (int l = 0; l <= k; ++l)
        pairs[size_t(k) * (k + 1) / 2 + l] = intern(types[l] | types[k]);
    }
    std::vector<uint32_t> fx(size), fxy(keys.size());
    for (int i = 0; i < n; ++i) {
      const auto x = types[i];
      for (int t = 0; t < size; ++t)
        fx[t] = f[t] + f[t | x];
      if (all_orders)
        value[1] += fourth(fx[0] - remove_empty);
      for (int j = i; j < n; ++j) {
        const auto y = types[j];
        const auto base = fx[0] + fx[y] - remove_empty;
        if (all_orders)
          value[2] += (i == j ? 1 : 2) * FourWide(fourth(base));
        for (size_t u = 0; u < keys.size(); ++u)
          fxy[u] = fx[keys[u]] + fx[keys[u] | y];
        for (int k = j; k < n; ++k) {
          const auto prefix = base + fxy[singles[k]];
          const unsigned rep = (i == j && j == k) ? 3 : (j == k ? 2 : 1);
          const unsigned mult = (i == k) ? 1 : (i == j || j == k ? 3 : 6);
          if (all_orders)
            value[3] += mult * FourWide(fourth(prefix));
          const size_t tri = size_t(k) * (k + 1) / 2;
          auto first = prefix + fxy[singles[k]] + fxy[pairs[tri + k]];
          value[4] += (4 * mult / (rep + 1)) * FourWide(fourth(first));
          FourWide sum = 0;
          for (int l = k + 1; l < n; ++l)
            sum += fourth(prefix + fxy[singles[l]] +
                          fxy[pairs[size_t(l) * (l + 1) / 2 + k]]);
          value[4] += (4 * mult) * sum;
        }
      }
    }
  }
};
static FourWide four_layers(const uint32_t *a, int na, const uint32_t *b,
                            int nb, int m, uint32_t next) {
  if (!na || !nb)
    return 0;
  const uint32_t full = (1u << (m + 3)) - 1;
  // Upper inclusion-exclusion restricts the available types before enumeration.
  const int sign_count = 1 << __builtin_popcount(next);
  long double lower_work = multisets(na, 4) * sign_count, upper_work = 0;
  for (uint32_t mask = next;; mask = (mask - 1) & next) {
    int q = 0;
    for (int i = 0; i < nb; ++i)
      q += ((b[i] & mask) == mask);
    upper_work += multisets(q, 4);
    if (!mask)
      break;
  }
  bool lower = lower_work <= upper_work;
  auto query = lower ? b : a;
  const int nquery = lower ? nb : na;
  std::vector<uint32_t> table(full + 1), f(full + 1), choices;
  for (int i = 0; i < nquery; ++i)
    ++table[lower ? query[i] : full ^ query[i]];
  for (uint32_t bit = 1; bit <= full; bit <<= 1)
    for (uint32_t base = 0; base <= full; base += 2 * bit)
      for (uint32_t t = base; t < base + bit; ++t)
        table[t] += table[t + bit];
  if (lower)
    choices.assign(a, a + na);
  FourWide answer = 0;
  for (uint32_t mask = next;; mask = (mask - 1) & next) {
    if (lower) {
      for (uint32_t t = 0; t <= full; ++t)
        f[t] = table[t | mask];
    } else {
      choices.clear();
      for (int i = 0; i < nb; ++i)
        if ((b[i] & mask) == mask)
          choices.push_back(full ^ b[i]);
    }
    FourMoments counts(choices, lower ? f : table, !lower, !lower);
    FourWide term = counts.value[4];
    if (!lower) {
      FourWide q = choices.size();
      term += q * (-4 * counts.value[3] +
                   q * (6 * counts.value[2] +
                        q * (-4 * counts.value[1] + q * counts.value[0])));
    }
    answer += __builtin_parity(mask) ? -term : term;
    if (!mask)
      break;
  }
  return answer;
}
} // namespace
