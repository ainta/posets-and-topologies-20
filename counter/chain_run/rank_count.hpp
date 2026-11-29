#pragma once
#include "dispatch.hpp"
#include "pack.hpp"
extern "C" int adjacent_count(const uint32_t *, int, const uint32_t *, int, int, uint32_t, int, int, char *, int);
// The calling shard owns the automorphism and the choice of the two label sets.
static Exact rank_profile_sum(const Parent &parent, int a, int b, int j, int k,
                              bool use_split) {
  GapPool low(parent, j), high(parent, k);
  Exact sum = 0;
  for (const Coloring &color : parent.colors) {
    const auto job = pack(parent, low, high, a, b, color, j == k);
    if (use_split) {
      auto ways = split_rank::solve(job);
      if (ways >> 124)
        throw std::runtime_error("rank count exceeds bound");
      sum += Exact(ways) * color.weight;
    } else {
      char out[48];
      if (j != k ||
          adjacent_count(job.l.data(), job.l.size(), job.r.data(), job.r.size(),
                         parent.m, job.nright, a, b, out, sizeof out))
        throw std::runtime_error("invalid legacy transfer");
      sum += Exact(out) * color.weight;
    }
  }
  return sum;
}
