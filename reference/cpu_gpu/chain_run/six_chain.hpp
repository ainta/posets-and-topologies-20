#pragma once
#include "chain.hpp"

// For a fixed chain each of the three maxima covers a prefix. At depth k
// there are at most (k+1)^3 color histories for any uncolored placement
// history.
struct SixChain {
  ChainPlan &plan;
  int narrow = 0;
  using SmallRow = array<uint64_t, 8>;
  vector<SmallRow> current, next, sums;
  vector<Row> wide_current, wide_next, wide_sums;
  array<uint8_t, 64> interval{};
  explicit SixChain(ChainPlan &x) : plan(x) {
    for (unsigned lo = 0; lo < 8; ++lo)
      for (unsigned hi = 0; hi < 8; ++hi)
        for (unsigned s = 1; s < 8; ++s)
          if (!(lo & ~s) && !(s & ~hi))
            interval[8 * lo + hi] |= 1u << s;
    vector<Count> a{1}, b, sum;
    int depth = 0;
    for (const auto &stage : plan.stages) {
      ++depth;
      sum.assign(stage.offsets.size() - 1, 0);
      for (size_t u = 0; u < sum.size(); ++u) {
        for (int i = stage.offsets[u]; i < stage.offsets[u + 1]; ++i)
          sum[u] += a[stage.sources[i]];
        if (sum[u] * depth * depth > UINT64_MAX)
          return;
      }
      b.assign(stage.nodes.size(), 0);
      for (auto arc : stage.arcs)
        b[arc.to] += sum[arc.from] * arc.factor;
      for (auto v : b)
        if (v * (depth + 1) * (depth + 1) > UINT64_MAX)
          return;
      ++narrow;
      a.swap(b);
    }
  }
  unsigned options(const Place &q, const Coloring &c) const {
    unsigned y = plan.p.full ^ q.J;
    unsigned lo = bool(c.A & y) | (unsigned(bool(c.B & y)) << 1) |
                  (unsigned(bool(c.D & y)) << 2);
    unsigned hi = !(q.D & ~c.A) | (unsigned(!(q.D & ~c.B)) << 1) |
                  (unsigned(!(q.D & ~c.D)) << 2);
    return interval[8 * lo + hi];
  }
  template <class T, class From>
  Count transfer(const Stage &stage, bool last,
                 const vector<array<From, 8>> &current,
                 vector<array<T, 8>> &next, vector<array<T, 8>> &sums) {
    Count result = 0;
    sums.resize(stage.offsets.size() - 1);
    for (size_t u = 0; u < sums.size(); ++u) {
      array<T, 8> v{};
      const auto &first = current[stage.sources[stage.offsets[u]]];
      for (int s = 1; s < 8; ++s)
        v[s] = first[s];
      for (int i = stage.offsets[u] + 1; i < stage.offsets[u + 1]; ++i) {
        const auto &src = current[stage.sources[i]];
        for (int s = 1; s < 8; ++s)
          v[s] += src[s];
      }
      sums[u] = v;
    }
    next.resize(stage.nodes.size());
    for (size_t dest = 0; dest < stage.nodes.size(); ++dest) {
      array<T, 8> v{};
      unsigned mask = plan.color_options[stage.nodes[dest].pos];
      const int lo = stage.target_arcs[dest], hi = stage.target_arcs[dest + 1];
      if (hi == lo + 1) {
        const auto arc = stage.arcs[lo];
        const auto &src = sums[arc.from];
        for (; mask; mask &= mask - 1) {
          int s = __builtin_ctz(mask);
          v[s] = src[s] * arc.factor;
        }
      } else {
        for (; mask; mask &= mask - 1) {
          int s = __builtin_ctz(mask);
          for (int e = lo; e < hi; ++e) {
            const auto arc = stage.arcs[e];
            v[s] += sums[arc.from][s] * arc.factor;
          }
        }
      }
      if (last) {
        Count subtotal = 0;
        for (int s = 1; s < 8; ++s)
          subtotal += v[s];
        result += Count(subtotal) *
                  (plan.denominator / (1 + pc(stage.nodes[dest].R)));
      } else {
        v[1] += v[3] + v[5] + v[7];
        v[2] += v[3] + v[6] + v[7];
        v[4] += v[5] + v[6] + v[7];
        v[3] += v[7];
        v[5] += v[7];
        v[6] += v[7];
        next[dest] = v;
      }
    }
    return result;
  }
  Count evaluate(const Coloring &col) {
    if (plan.stages.empty())
      return 0;
    for (size_t i = 0; i < plan.pl.size(); ++i)
      plan.color_options[i] = options(plan.pl[i], col);
    current.assign(1, SmallRow{});
    for (int s = 1; s < 8; ++s)
      current[0][s] = 1;
    Count result = 0;
    for (size_t d = 0; d < plan.stages.size(); ++d) {
      const auto &stage = plan.stages[d];
      const bool last = d + 1 == plan.stages.size();
      if (d < size_t(narrow)) {
        result = transfer(stage, last, current, next, sums);
        current.swap(next);
      } else {
        result =
            (d == size_t(narrow))
                ? transfer(stage, last, current, wide_next, wide_sums)
                : transfer(stage, last, wide_current, wide_next, wide_sums);
        wide_current.swap(wide_next);
      }
    }
    return result;
  }
};
