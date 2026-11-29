#pragma once
#include "kernel.hpp"
#include "model.hpp"
struct GapPool {
  Mask lower = 0, prev, next;
  std::vector<Place> places_in_gap;
  GapPool(const Parent &parent, int gap) {
    for (int i = 0; i < gap; ++i)
      lower |= parent.layers[i];
    prev = gap ? parent.layers[gap - 1] : 0;
    next = gap < int(parent.layers.size()) ? parent.layers[gap] : 0;
    places_in_gap = places(parent, lower);
  }
};
static unsigned color_options(Place q, const Coloring &c, Mask full) {
  static constexpr auto lut = []() {
    std::array<unsigned, 64> v{};
    for (unsigned l = 0; l < 8; ++l)
      for (unsigned h = 0; h < 8; ++h)
        for (unsigned s = 1; s < 8; ++s)
          if (!(l & ~s) && !(s & ~h))
            v[l * 8 + h] |= 1u << s;
    return v;
  }();
  const Mask u = full ^ q.J;
  unsigned l = bool(u & c.A) + 2 * bool(u & c.B) + 4 * bool(u & c.D);
  unsigned h = !(q.D & ~c.A) + 2 * !(q.D & ~c.B) + 4 * !(q.D & ~c.D);
  return lut[8 * l + h];
}
static split_rank::Packed pack(const Parent &p, const GapPool &lo,
                               const GapPool &hi, int a, int b,
                               const Coloring &col, bool adjacent) {
  const Mask between = hi.lower ^ lo.lower, top = p.full ^ hi.lower;
  split_rank::Packed out{
      {}, {},      adjacent ? 0u : lo.next, hi.next, (1u << (p.m + 3)) - 1, a,
      b,  adjacent};
  out.l.reserve(lo.places_in_gap.size() * 2);
  out.r.reserve(hi.places_in_gap.size() * 2);
  for (Place q : lo.places_in_gap) {
    bool eligible = !lo.prev || (q.D & lo.prev);
    // An adjacent upper vertex must have a lower predecessor. Its parent
    // down-set therefore contains that predecessor's previous-rank witness.
    if (!eligible)
      continue;
    Mask code = q.D | ((~q.J) & between) | (q.J & top);
    for (auto opts = color_options(q, col, p.full); opts; opts &= opts - 1) {
      Mask x = code | ((7u ^ __builtin_ctz(opts)) << p.m);
      if (adjacent)
        out.r.push_back(x);
      out.l.push_back(x);
    }
  }
  if (!adjacent)
    for (Place q : hi.places_in_gap) {
      if (hi.prev && !(q.D & hi.prev))
        continue;
      Mask code = (q.D & lo.lower) | ((~q.D) & between) | (q.J & top);
      for (auto opts = color_options(q, col, p.full); opts; opts &= opts - 1)
        out.r.push_back(code | ((7u ^ __builtin_ctz(opts)) << p.m));
    }
  return out;
}
