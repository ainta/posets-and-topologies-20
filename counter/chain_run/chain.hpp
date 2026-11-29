#pragma once
#include "model.hpp"

struct State {
  int pos;
  Mask E, R;
};
struct Arc {
  int from, to, factor;
};
struct Stage {
  // Each source list is the set of preceding placements dominated by a target.
  // Multiple outgoing placements can share a list. Its sum is evaluated once.
  vector<int> sources;
  vector<int> offsets{0};
  vector<Arc> arcs;
  vector<State> nodes;
  vector<int> target_arcs;
};
using Row = array<Count, 8>;
struct ChainPlan {
  const Parent &p;
  int h, limit, denominator;
  bool budget_exceeded = false;
  vector<Place> pl;
  vector<Stage> stages;
  vector<uint8_t> color_options;
  vector<Row> current, next, sums;
  explicit ChainPlan(const Parent &parent, int length, int width, size_t arc_limit = SIZE_MAX)
      : p(parent), h(length), limit(width), denominator(1), pl(places(p)), color_options(pl.size()) {
    for (int i = 2; i <= limit; ++i)
      denominator = lcm(denominator, i);
    if (p.remaining_height[0] > h)
      return;
    size_t arcs_used = 0;
    vector<State> source{{0, 0, 0}}; // first placement in the lattice has (D,J)=(0,0).
    for (int step = 1; step <= h; ++step) {
      Stage stage;
      unordered_map<uint64_t, vector<int>> groups;
      for (int i = 0; i < (int)source.size(); ++i)
        groups[(uint64_t(source[i].E) << p.m) | source[i].R].push_back(i);
      unordered_map<uint64_t, int> target_ids;
      for (auto &[key, group] : groups) {
        Mask E = key >> p.m, previous = key & p.full;
        map<vector<int>, int> lookup;
        for (int j = 0; j < (int)pl.size(); ++j) {
          auto [D, J] = pl[j];
          if ((D & ~E) || (E & ~J))
            continue;
          Mask R = p.available[E] & J, F = E | R;
          if (pc(R) >= limit || pc(p.full ^ F) > (h - step) * (limit - 1) ||
              p.remaining_height[F] > h - step)
            continue;
          vector<int> sources;
          sources.reserve(group.size());
          for (int k : group) {
            auto prev = pl[source[k].pos];
            if (!(prev.D & ~D) && !(prev.J & ~J))
              sources.push_back(k);
          }
          if (sources.empty())
            continue;
          int id = stage.offsets.size() - 1;
          auto [it, new_list] = lookup.emplace(sources, id);
          id = it->second;
          if (new_list) {
            stage.sources.insert(stage.sources.end(), sources.begin(), sources.end());
            stage.offsets.push_back(stage.sources.size());
          }
          uint64_t dest_key = (uint64_t(j) << (2 * p.m)) | (F << p.m) | R;
          auto [target, fresh] = target_ids.emplace(dest_key, stage.nodes.size());
          if (fresh)
            stage.nodes.push_back({j, F, R});
          if (++arcs_used > arc_limit) {
            stages.clear();
            budget_exceeded = true;
            return;
          }
          stage.arcs.push_back(
              {id, target->second, step == 1 ? 1 : denominator / (1 + pc(D & previous))});
        }
      }
      vector<int> starts(stage.nodes.size() + 1, 0);
      for (auto arc : stage.arcs)
        ++starts[arc.to + 1];
      partial_sum(starts.begin(), starts.end(), starts.begin());
      vector<int> cursor = starts;
      vector<Arc> ordered(stage.arcs.size());
      for (auto arc : stage.arcs)
        ordered[cursor[arc.to]++] = arc;
      stage.arcs.swap(ordered);
      stage.target_arcs = std::move(starts);
      source = stage.nodes;
      stages.push_back(std::move(stage));
      if (source.empty()) {
        stages.clear();
        return;
      }
    }
  }
  Count evaluate(const Coloring &color) {
    if (stages.empty())
      return 0;
    for (int k = 0; k < (int)pl.size(); ++k)
      color_options[k] = allowed(pl[k], color, p.full);
    current.assign(1, {});
    current[0][7] = 1;
    for (const auto &stage : stages) {
      sums.resize(stage.offsets.size() - 1);
      for (int u = 0; u < (int)sums.size(); ++u) {
        Row v{};
        for (int i = stage.offsets[u]; i < stage.offsets[u + 1]; ++i) {
          const Row &a = current[stage.sources[i]];
          for (int s = 1; s < 8; ++s)
            v[s] += a[s];
        }
        // Transform each predecessor sum into the sums over supersets of color s.
        v[3] += v[7];
        v[5] += v[7];
        v[6] += v[7];
        v[1] += v[3] + v[5] - v[7];
        v[2] += v[3] + v[6] - v[7];
        v[4] += v[5] + v[6] - v[7];
        sums[u] = v;
      }
      next.resize(stage.nodes.size());
      for (int dest = 0; dest < (int)stage.nodes.size(); ++dest) {
        Row v{};
        unsigned mask = color_options[stage.nodes[dest].pos];
        int lo = stage.target_arcs[dest], hi = stage.target_arcs[dest + 1];
        for (; mask; mask &= mask - 1) {
          int color = __builtin_ctz(mask);
          Count total = 0;
          for (int e = lo; e < hi; ++e) {
            auto arc = stage.arcs[e];
            total += sums[arc.from][color] * arc.factor;
          }
          v[color] = total;
        }
        next[dest] = v;
      }
      swap(current, next);
    }
    Count result = 0;
    const auto &last = stages.back();
    for (int i = 0; i < (int)last.nodes.size(); ++i) {
      Count sum = 0;
      for (int s = 1; s < 8; ++s)
        sum += current[i][s];
      result += sum * (denominator / (1 + pc(last.nodes[i].R)));
    }
    return result;
  }
};
