#pragma once
#include "kernel.hpp"
namespace split_rank {
// Each bit identifies a distinct allowed placement of a lower vertex.
// Keeping repeated masks as separate bits preserves their multiplicities.
static Wide small_upper(const Packed &job) {
  if (job.b > 2)
    throw std::logic_error("small_upper requires one or two upper vertices");
  if (job.l.empty() || job.r.empty())
    return 0;
  const size_t blocks = (job.l.size() + 63) / 64, nr = job.r.size();
  std::vector<uint64_t> match(nr * blocks), allowed(blocks),
      restricted(match.size());
  std::vector<uint32_t> singles(nr);
  std::vector<Wide> only_one(nr);
  for (size_t i = 0; i < nr; ++i) {
    for (size_t x = 0; x < job.l.size(); ++x) {
      if (!(job.l[x] & ~job.r[i]))
        match[i * blocks + x / 64] |= uint64_t(1) << (x % 64);
    }
  }
  Wide total = 0;
  for (Mask missing = job.nleft;; missing = (missing - 1) & job.nleft) {
    std::fill(allowed.begin(), allowed.end(), 0);
    uint32_t count = 0;
    for (size_t x = 0; x < job.l.size(); ++x) {
      if (!(job.l[x] & missing)) {
        allowed[x / 64] |= uint64_t(1) << (x % 64);
        ++count;
      }
    }
    for (size_t i = 0; i < nr; ++i) {
      uint32_t n = 0;
      for (size_t k = 0; k < blocks; ++k) {
        uint64_t bits = match[i * blocks + k] & allowed[k];
        restricted[i * blocks + k] = bits;
        n += __builtin_popcountll(bits);
      }
      singles[i] = n;
      if (job.b == 1 || job.adjacent)
        only_one[i] = raised(count + n, job.a);
    }
    Wide subtotal = 0, empty = raised(count, job.a);
    for (size_t i = 0; i < nr; ++i) {
      if (job.b == 1) {
        if (!(job.r[i] & job.nright))
          subtotal += only_one[i] - (job.adjacent ? empty : 0);
        continue;
      }
      Mask need = job.r[i] & job.nright;
      for (size_t j = i; j < nr; ++j) {
        if (need & job.r[j])
          continue;
        uint32_t common = 0;
        for (size_t k = 0; k < blocks; ++k)
          common += __builtin_popcountll(restricted[i * blocks + k] &
                                         match[j * blocks + k]);
        Wide ways = raised(count + singles[i] + singles[j] + common, job.a);
        if (job.adjacent)
          ways += empty - only_one[i] - only_one[j];
        subtotal += (i == j ? 1 : 2) * ways;
      }
    }
    total += __builtin_parity(missing) ? -subtotal : subtotal;
    if (!missing)
      break;
  }
  return total;
}
} // namespace split_rank
