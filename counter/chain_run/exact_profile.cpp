#include "../speedups/adjacent_native.cpp"
#include "baseline-profile.hpp"
#include "model.hpp"
#include "rank_count.hpp"
// Arguments give the two rank indices in the original ordered profile.
int main(int argc, char **argv) {
  if (argc < 6)
    return 2;
  init_model();
  bool split = std::string(argv[1]) == "split";
  int j = std::stoi(argv[2]), s = std::stoi(argv[3]);
  std::vector<int> ranks;
  for (int i = 4; i < argc; ++i)
    ranks.push_back(std::stoi(argv[i]));
  int a = ranks.at(j), b = ranks.at(s),
      n = std::accumulate(ranks.begin(), ranks.end(), 0), m = n - a - b;
  if (m > 11 || j >= s || (!split && j + 1 != s))
    return 2;
  ranks.erase(ranks.begin() + s);
  ranks.erase(ranks.begin() + j);
  graph g[16];
  int words, size;
  boolean directed;
  Exact total = 0;
  uint64_t processed = 0;
  while (readgg(stdin, g, 0, &words, &size, &directed)) {
    if (size != m || !directed)
      return 2;
    std::vector<Mask> pred(m);
    std::vector<int> rank(m), width;
    for (int i = 0; i < m; ++i) {
      if (rank[i] == int(width.size()))
        width.push_back(0);
      ++width[rank[i]];
      setword row = g[i * words];
      while (row) {
        int k;
        TAKEBIT(k, row);
        pred[k] |= pred[i] | (1u << i);
        rank[k] = std::max(rank[k], rank[i] + 1);
      }
    }
    if (width != ranks)
      continue;
    static DEFAULTOPTIONS_DIGRAPH(options);
    statsblk stats;
    int lab[16], ptn[16], orbits[16];
    densenauty(g, lab, ptn, orbits, &options, &stats, words, m, nullptr);
    uint64_t aut =
        std::llround(stats.grpsize1 * std::pow(10.0, stats.grpsize2));
    if (!aut || fac[m] % aut)
      throw std::runtime_error("automorphism");
    Parent parent(pred);
    Exact colors = split ? rank_profile_sum(parent, a, b, j, s - 1, true)
                         : prior_profile_sum(parent, a, b, j);
    total += colors * (fac[m] / aut);
    ++processed;
  }
  std::cout << processed << ' ' << total * (fac[n] / fac[a] / fac[b] / fac[m])
            << '\n';
}
