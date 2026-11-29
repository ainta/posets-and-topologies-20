#pragma once
#include "rank_count.hpp"
static Exact prior_profile_sum(const Parent &p, int a, int b, int j) {
  GapPool gap(p, j);
  Exact sum = 0;
  for (const Coloring &c : p.colors) {
    std::vector<Mask> lower, upper;
    for (Place q : gap.places_in_gap) {
      Mask code = q.D | (q.J & ~gap.lower);
      for (unsigned opt = allowed(q, c, p.full); opt; opt &= opt - 1) {
        Mask x = code | ((7u ^ __builtin_ctz(opt)) << p.m);
        upper.push_back(x);
        if (!gap.prev || (q.D & gap.prev))
          lower.push_back(x);
      }
    }
    char out[48];
    if (adjacent_count(lower.data(), lower.size(), upper.data(), upper.size(),
                       p.m, gap.next, a, b, out, sizeof out))
      throw std::runtime_error("original transfer");
    sum += Exact(out) * c.weight;
  }
  return sum;
}
