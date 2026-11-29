// Reuse the coloring orbit weights and parent order from the previous CPU implementation.
#pragma once
#include "color_orbits.hpp"
#ifndef T20_STANDALONE
#include <boost/multiprecision/cpp_int.hpp>
#endif
#include <chrono>
#include <cmath>
#include <iostream>
#include <memory>
#ifndef T20_STANDALONE
#define WORDSIZE 64
extern "C" {
#include "gtools.h"
#include "nautinv.h"
}
#endif
#include <ctime>
#include <fstream>
#include <iomanip>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <unordered_map>
using Mask = uint32_t;
using Count = __uint128_t;
#ifndef T20_STANDALONE
using Exact = boost::multiprecision::cpp_int;
#endif
inline void init_model() {
  init_color_perms();
  fac[0] = 1;
  for (int i = 1; i <= 20; ++i) {
    fac[i] = fac[i - 1] * i;
  }
}
struct Parent {
  int m;
  Mask full;
  vector<Mask> pred, ideals;
  vector<int> height, size;
  vector<Mask> layers, available;
  vector<int> remaining_height;
  vector<Coloring> colors;
  explicit Parent(vector<Mask> strict, bool make_colors = true)
      : m(strict.size()), full((1u << m) - 1), pred(strict), available(full + 1),
        remaining_height(full + 1) {
    height.resize(m);
    ideals = {0};
    for (int i = 0; i < m; ++i) {
      for (Mask x = pred[i]; x; x &= x - 1)
        height[i] = max(height[i], height[__builtin_ctz(x)] + 1);
      if (height[i] == (int)layers.size()) {
        layers.push_back(0);
        size.push_back(0);
      }
      layers[height[i]] |= 1u << i;
      ++size[height[i]];
      int old = ideals.size();
      for (int k = 0; k < old; ++k)
        if (!(pred[i] & ~ideals[k]))
          ideals.push_back(ideals[k] | (1u << i));
    }
    ColorEnumerator c(m);
    for (int i = 0; i < m; ++i)
      c.pred[i] = pred[i] | (1u << i);
    if (make_colors) c.make_colorings();
    colors = std::move(c.colors);
    for (auto E : ideals) {
      int r[12] = {};
      for (int i = 0; i < m; ++i)
        if (!(E & (1u << i))) {
          auto p = pred[i] & ~E;
          if (!p)
            available[E] |= 1u << i;
          r[i] = 1;
          for (; p; p &= p - 1)
            r[i] = max(r[i], 1 + r[__builtin_ctz(p)]);
          remaining_height[E] = max(remaining_height[E], r[i]);
        }
    }
  }
};
struct Place {
  Mask D, J;
};
inline vector<Place> places(const Parent &p, Mask lower = UINT32_MAX) {
  const bool gap = lower != UINT32_MAX;
  vector<Place> out;
  for (Mask J : p.ideals) {
    if (gap && (lower & ~J))
      continue;
    Mask can = gap ? lower : J;
    for (Mask u = p.full ^ J; u; u &= u - 1)
      can &= p.pred[__builtin_ctz(u)];
    for (Mask D : p.ideals)
      if (!(D & ~can))
        out.push_back({D, J});
  }
  return out;
}
inline uint8_t allowed(Place p, const Coloring &c, Mask full) {
  Mask ideals[] = {c.A, c.B, c.D};
  int low = 0, high = 0;
  for (int i = 0; i < 3; ++i) {
    if (ideals[i] & (full ^ p.J))
      low |= 1 << i;
    if (!(p.D & ~ideals[i]))
      high |= 1 << i;
  }
  if (low & ~high)
    return 0;
  unsigned ans = 0;
  for (int s = 1; s < 8; ++s)
    if (!(low & ~s) && !(s & ~high))
      ans |= 1u << s;
  return ans;
}
inline vector<Mask> parse_parent(const string &s) {
  vector<Mask> p;
  istringstream in(s);
  Mask v;
  while (in >> v)
    p.push_back(v);
  return p;
}
