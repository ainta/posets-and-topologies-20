#pragma once
#include "chain.hpp"

// At a rank boundary, D is contained in E and J contains E. Compatibility of
// two attachments is thus ordinary submask inclusion on D | (J outside E).
struct StreamedChain {
  const Parent &p;
  int h, limit, den = 1;
  vector<Place> pl;
  vector<int> pos_index;
  struct Gap {
    vector<int> positions;
    vector<pair<int, int>> edges;
  };
  vector<Gap> gaps;
  vector<Mask> twins;
  StreamedChain(const Parent &q, int length, int width)
      : p(q), h(length), limit(width), pl(places(q)), pos_index(1u << (2 * q.m), -1), gaps(q.full + 1) {
    for (int i = 2; i <= limit; ++i)
      den = lcm(den, i);
    for (int i = 0; i < (int)pl.size(); ++i)
      pos_index[(pl[i].D << q.m) | pl[i].J] = i;
    vector<Mask> succ(q.m);
    for (int i = 0; i < q.m; ++i)
      for (Mask x = q.pred[i]; x; x &= x - 1)
        succ[__builtin_ctz(x)] |= 1u << i;
    Mask used = 0;
    for (int i = 0; i < q.m; ++i)
      if (!(used & (1u << i))) {
        Mask group = 0;
        for (int j = i; j < q.m; ++j)
          if (q.pred[i] == q.pred[j] && succ[i] == succ[j])
            group |= 1u << j;
        used |= group;
        if (pc(group) > 1)
          twins.push_back(group);
      }
    for (Mask E : q.ideals) {
      auto &gap = gaps[E];
      vector<int> lookup(q.full + 1, -1);
      for (int i = 0; i < (int)pl.size(); ++i) {
        auto [D, J] = pl[i];
        if ((D & ~E) || (E & ~J))
          continue;
        lookup[D | (J & ~E)] = gap.positions.size();
        gap.positions.push_back(i);
      }
      // The upper side comes first in a linear extension of the attachment lattice.
      for (int side = 0; side < 2; ++side)
        for (int bit = 0; bit < q.m; ++bit) {
          Mask b = 1u << bit;
          if (bool(E & b) != bool(side))
            continue;
          for (int j = 0; j < (int)gap.positions.size(); ++j) {
            auto [D, J] = pl[gap.positions[j]];
            Mask x = D | (J & ~E);
            if ((x & b) && lookup[x ^ b] >= 0)
              gap.edges.emplace_back(lookup[x ^ b], j);
          }
        }
    }
  }
  using Sparse = unordered_map<int, Row>;
  using Groups = unordered_map<uint32_t, Sparse>;
  Count evaluate(const Coloring &col) {
    if (p.remaining_height[0] > h)
      return 0;
    vector<uint8_t> legal(pl.size());
    for (int i = 0; i < (int)pl.size(); ++i)
      legal[i] = allowed(pl[i], col, p.full);
    vector<Mask> symmetric;
    for (Mask g : twins)
      for (int s = 1; s < 8; ++s) {
        Mask k = g & (s & 1 ? col.A : ~col.A) & (s & 2 ? col.B : ~col.B) & (s & 4 ? col.D : ~col.D);
        if (pc(k) > 1)
          symmetric.push_back(k);
      }
    Groups old, nxt;
    old[0][0][7] = 1;
    vector<Row> vals;
    for (int step = 1; step <= h; ++step) {
      nxt.clear();
      for (auto &[group, src] : old) {
        Mask E = group >> p.m, R0 = group & p.full;
        const auto &gap = gaps[E];
        vals.assign(gap.positions.size(), {});
        for (int i = 0; i < (int)gap.positions.size(); ++i) {
          auto it = src.find(gap.positions[i]);
          if (it == src.end())
            continue;
          auto v = it->second;
          v[3] += v[7];
          v[5] += v[7];
          v[6] += v[7];
          v[1] += v[3] + v[5] - v[7];
          v[2] += v[3] + v[6] - v[7];
          v[4] += v[5] + v[6] - v[7];
          vals[i] = v;
        }
        for (auto [lo, hi] : gap.edges)
          for (int s = 1; s < 8; ++s)
            vals[hi][s] += vals[lo][s];
        for (int k = 0; k < (int)gap.positions.size(); ++k) {
          int idx = gap.positions[k];
          unsigned opt = legal[idx];
          if (!opt)
            continue;
          Mask D = pl[idx].D, J = pl[idx].J, R = p.available[E] & J, F = E | R;
          if (pc(R) >= limit || pc(p.full ^ F) > (h - step) * (limit - 1) ||
              p.remaining_height[F] > h - step)
            continue;
          unsigned nonzero = 0;
          for (unsigned mask = opt; mask; mask &= mask - 1) {
            int s = __builtin_ctz(mask);
            if (vals[k][s])
              nonzero |= 1u << s;
          }
          if (!nonzero)
            continue;
          int factor = step == 1 ? 1 : den / (1 + pc(D & R0));
          // Group states under permutations of equally colored structural twins.
          // Old masses count all paths in an orbit. Enumerating labeled successors
          // from its representative and then normalizing gives the next orbit mass.
          for (Mask g : symmetric) {
            int nd = pc(D & g), ne = pc((F & ~R & ~D) & g), nr = pc(R & g), nj = pc((J & ~F) & g);
            D &= ~g;
            J &= ~g;
            F &= ~g;
            R &= ~g;
            Mask x = g;
            for (int t = 0; t < nd; ++t, x &= x - 1) {
              Mask b = x & -x;
              D |= b;
              F |= b;
              J |= b;
            }
            for (int t = 0; t < ne; ++t, x &= x - 1) {
              Mask b = x & -x;
              F |= b;
              J |= b;
            }
            for (int t = 0; t < nr; ++t, x &= x - 1) {
              Mask b = x & -x;
              R |= b;
              F |= b;
              J |= b;
            }
            for (int t = 0; t < nj; ++t, x &= x - 1)
              J |= x & -x;
          }
          int dest = pos_index[(D << p.m) | J];
          assert(dest >= 0);
          Row &out = nxt[(F << p.m) | R][dest];
          for (; nonzero; nonzero &= nonzero - 1) {
            int s = __builtin_ctz(nonzero);
            out[s] += vals[k][s] * factor;
          }
        }
      }
      old.swap(nxt);
    }
    Count final = 0;
    for (auto &[g, states] : old) {
      int weight = den / (1 + pc(g & p.full));
      for (auto &[i, row] : states)
        for (int s = 1; s < 8; ++s)
          final += weight * row[s];
    }
    return final;
  }
};
