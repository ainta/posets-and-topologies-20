#include "../speedups/adjacent_native.cpp"
#include "six_chain.hpp"
#include "streamed_chain.hpp"
#include "summed_stream.hpp"
#define T20_USE_UPSTREAM_MODEL
#include "fast_stream.hpp"

#include "rank_count.hpp"
#include "routes.hpp"

static uint64_t binomial(int n, int k) { return fac[n] / fac[k] / fac[n - k]; }
// A complete rank profile selects one deletion gap on every worker.
static int removal_gap(const vector<int> &ranks) {
  static constexpr int terminal_profiles[][5] = {
      {3, 3, 4, 3, 4}, {3, 4, 3, 4, 3}, {4, 2, 4, 3, 4}, {3, 4, 3, 3, 4}};
  if (ranks.size() == 5) {
    for (const auto &profile : terminal_profiles)
      if (std::equal(ranks.begin(), ranks.end(), profile))
        return 3;
  }
  int best = 0;
  for (int i = 1; i + 1 < int(ranks.size()); ++i)
    if (ranks[i] + ranks[i + 1] > ranks[best] + ranks[best + 1])
      best = i;
  return best;
}

static Exact pair_term(const Parent &p, int n, int threshold) {
  if (n == 17 && threshold == 6) {
    Exact sum = 0;
    for (const RankRoute &route : target_routes(p.size))
      sum +=
          rank_profile_sum(p, route.a, route.b, route.j, route.k, route.split) *
          binomial(n, route.a) * binomial(n - route.a, route.b);
    return sum;
  }
  if (p.layers.size() + 2 >= size_t(threshold))
    return 0;
  for (int w : p.size)
    if (w >= threshold)
      return 0;
  Exact sum = 0;
  for (int a = 1; a < threshold; ++a) {
    int b = n - p.m - a;
    if (b < 1 || b >= threshold || a + b < threshold)
      continue;
    Mask lower = 0;
    for (int j = 0; j <= (int)p.layers.size(); ++j) {
      vector<int> ranks = p.size;
      ranks.insert(ranks.begin() + j, {a, b});
      if (removal_gap(ranks) == j) {
        Mask prev = j ? p.layers[j - 1] : 0,
             nex = j < (int)p.layers.size() ? p.layers[j] : 0;
        auto admissible = places(p, lower);
        Exact gap = 0;
        for (auto col : p.colors) {
          vector<Mask> A, B;
          for (auto attach : admissible) {
            unsigned opt = allowed(attach, col, p.full);
            for (; opt; opt &= opt - 1) {
              int s = __builtin_ctz(opt);
              Mask x = attach.D | (attach.J & ~lower) | ((7u ^ s) << p.m);
              B.push_back(x);
              if (!prev || (attach.D & prev))
                A.push_back(x);
            }
          }
          char out[48];
          if (adjacent_count(A.data(), A.size(), B.data(), B.size(), p.m, nex,
                             a, b, out, sizeof out))
            throw runtime_error("invalid adjacent-layer transfer");
          gap += Exact(out) * col.weight;
        }
        sum += gap * binomial(n, a) * binomial(n - a, b);
      }
      if (j < (int)p.layers.size())
        lower |= p.layers[j];
    }
  }
  return sum;
}
int main(int argc, char **argv) {
  if (argc != 5)
    return 2;
  string mode = argv[1];
  const int n = stoi(argv[2]), threshold = stoi(argv[3]), m = stoi(argv[4]);
  if (n < 1 || n > 17 || threshold < 2 || threshold > 6 || m < 0 || m > 11 ||
      m > n || (mode != "chain" && mode != "pair"))
    return 2;
  init_model();
  Exact total = 0;
  uint64_t parents_read = 0;
  int h = n - m, b = threshold - 1;
  int den = 1;
  for (int i = 2; i <= b; ++i)
    den = lcm(den, i);
  auto add = [&](vector<Mask> pred, uint64_t labels) {
    ++parents_read;
    Parent p(pred, mode == "pair");
    if (mode == "pair") {
      total += labels * pair_term(p, n, threshold);
      return;
    }
    if (h < threshold || h * b < n || p.remaining_height[0] > h)
      return;
    Exact subtotal = 0;
    // For large lattices, the streamed evaluator avoids a huge compiled plan.
    unique_ptr<ChainPlan> plan;
    if (p.ideals.size() <= 256)
      plan = make_unique<ChainPlan>(p, h, b, 12000000);
    if (plan && !plan->budget_exceeded) {
      subtotal = Exact(sum_chain(*plan));
    } else {
      plan.reset();
      FastStream streamed(p, h, b);
      subtotal = Exact(streamed.evaluate());
    }
    total += labels * subtotal;
  };
  if (m == 0)
    add({}, 1);
  else {
    graph g[16];
    int size, words;
    boolean directed;
    while (readgg(stdin, g, 0, &words, &size, &directed)) {
      if (size != m || !directed)
        throw runtime_error("expected genposetg m t input");
      vector<Mask> pred(m);
      for (int i = 0; i < m; ++i) {
        setword row = g[i * words];
        while (row) {
          int j;
          TAKEBIT(j, row);
          if (j <= i)
            throw runtime_error("topological order required");
          pred[j] |= pred[i] | (1u << i);
        }
      }
      vector<int> ranks(m);
      vector<int> widths;
      for (int i = 0; i < m; ++i) {
        for (Mask x = pred[i]; x; x &= x - 1)
          ranks[i] = max(ranks[i], ranks[__builtin_ctz(x)] + 1);
        if (ranks[i] == (int)widths.size())
          widths.push_back(0);
        ++widths[ranks[i]];
      }
      bool possible =
          (mode == "chain")
              ? (h >= threshold && h * b >= n && widths.size() <= size_t(h))
              : (widths.size() + 2 < size_t(threshold) &&
                 *max_element(widths.begin(), widths.end()) < threshold);
      if (possible && mode == "pair" && n == 17 && threshold == 6) {
        possible = !target_routes(widths).empty();
      } else if (possible && mode == "pair") {
        possible = false;
        for (int a = 1; a < threshold && !possible; ++a) {
          int b = n - m - a;
          if (b < 1 || b >= threshold || a + b < threshold)
            continue;
          for (int j = 0; j <= (int)widths.size(); ++j) {
            vector<int> r = widths;
            r.insert(r.begin() + j, {a, b});
            if (removal_gap(r) == j) {
              possible = true;
              break;
            }
          }
        }
      }
      if (!possible) {
        ++parents_read;
        continue;
      }
      static DEFAULTOPTIONS_DIGRAPH(options);
      statsblk stats;
      int lab[16], partition[16], orbits[16];
      densenauty(g, lab, partition, orbits, &options, &stats, words, m,
                 nullptr);
      uint64_t aut = llround(stats.grpsize1 * pow(10., stats.grpsize2));
      if (!aut || fac[m] % aut)
        throw runtime_error("invalid automorphism weight");
      add(pred, fac[m] / aut);
    }
  }
  Exact divisor = 1;
  if (mode == "chain") {
    total *= fac[n] / fac[m];
    for (int i = 0; i < h; ++i)
      divisor *= den;
  }
  cout << "parents " << parents_read << "\nnumerator " << total
       << "\ndenominator " << divisor << "\n";
  return 0;
}
