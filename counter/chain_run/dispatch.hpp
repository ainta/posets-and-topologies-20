#pragma once
#include "table_upper.hpp"
#include "two_upper.hpp"
namespace split_rank {
enum class UpperMethod { moment, incidence, subset };
static UpperMethod upper_method(const Packed &z) {
  if (z.b == 1)
    return UpperMethod::incidence;
  if (z.b == 2) {
    if (z.r.size() < 28 && z.l.size() < 300)
      return UpperMethod::incidence;
    return UpperMethod::subset;
  }
  if (z.b == 3 && !z.adjacent && z.r.size() <= 200 &&
      choose_count(z.r.size(), 3) * (1u << __builtin_popcount(z.nleft)) <
          2 * work_estimate(z, true))
    return UpperMethod::subset;
  return UpperMethod::moment;
}
static Wide solve(const Packed &job) {
  switch (upper_method(job)) {
  case UpperMethod::subset:
    return table_upper(job);
  case UpperMethod::incidence:
    return small_upper(job);
  case UpperMethod::moment:
    return exact(job, work_estimate(job, true) <= work_estimate(job, false));
  }
  throw std::logic_error("unknown kernel");
}
} // namespace split_rank
