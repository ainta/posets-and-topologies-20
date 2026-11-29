#include "../speedups/adjacent_native.cpp"
#include "six_chain.hpp"
#include <filesystem>
namespace fs = std::filesystem;
using Clock = chrono::steady_clock;
extern "C" int baseline_adjacent(const uint32_t *, int, const uint32_t *, int,
                                 int, uint32_t, int, int, char *, int);
template <class T> void put(const fs::path &d, string key, const vector<T> &x) {
  ofstream f(d / (key + ".bin"), ios::binary);
  f.write((const char *)x.data(), x.size() * sizeof(T));
  if (!f)
    throw runtime_error("write failed");
}
using I = vector<int32_t>;
static double elapsed(Clock::time_point s) {
  return chrono::duration<double>(Clock::now() - s).count();
}
int main(int argc, char **argv) {
  if (argc != 4 && argc != 5)
    return 2;
  const bool large = argc == 5 && std::string(argv[4]) == "large";
  fs::path root(argv[2]);
  int draws = stoi(argv[3]);
  init_model();
  string line;
  mt19937_64 rng(534321);
  while (getline(cin, line)) {
    istringstream in(line);
    string key;
    in >> key;
    fs::path dir = root / key;
    fs::create_directories(dir);
    if (string(argv[1]) == "chain") {
      vector<Mask> pred;
      for (Mask x; in >> x;)
        pred.push_back(x);
      auto start = Clock::now();
      Parent p(pred);
      ChainPlan plan(p, 6, 5, p.ideals.size() > 320 ? 12000000 : SIZE_MAX);
      if (plan.budget_exceeded || plan.stages.empty()) {
        fs::remove(dir);
        continue;
      }
      SixChain fast(plan);
      double setup = elapsed(start);
      shuffle(p.colors.begin(), p.colors.end(), rng);
      int k = min((int)p.colors.size(), draws);
      I colors, factor;
      vector<uint64_t> expected;
      for (int i = 0; i < k; ++i) {
        auto c = p.colors[i];
        colors.insert(colors.end(), {int(c.A), int(c.B), int(c.D)});
      }
      start = Clock::now();
      for (int i = 0; i < k; ++i) {
        Count v = plan.evaluate(p.colors[i]);
        expected.push_back(uint64_t(v));
        expected.push_back(uint64_t(v >> 64));
      }
      double old = elapsed(start);
      start = Clock::now();
      for (int i = 0; i < k; ++i) {
        Count v = fast.evaluate(p.colors[i]);
        if (uint64_t(v) != expected[2 * i] ||
            uint64_t(v >> 64) != expected[2 * i + 1])
          throw runtime_error("chain");
      }
      double now = elapsed(start);
      put(dir, "colors", colors);
      put(dir, "expected", expected);
      for (int i = 0; i < 6; ++i) {
        auto &s = plan.stages[i];
        I arcs, masks;
        for (auto a : s.arcs)
          arcs.insert(arcs.end(), {a.from, a.factor});
        for (auto n : s.nodes) {
          auto q = plan.pl[n.pos];
          masks.insert(masks.end(), {int(q.D), int(p.full ^ q.J)});
          if (i == 5)
            factor.push_back(plan.denominator / (1 + pc(n.R)));
        }
        string pre = to_string(i) + "_";
        put(dir, pre + "src", s.sources);
        put(dir, pre + "offset", s.offsets);
        put(dir, pre + "dst", s.target_arcs);
        put(dir, pre + "arcs", arcs);
        put(dir, pre + "masks", masks);
      }
      put(dir, "factor", factor);
      ofstream f(dir / "meta");
      f << "chain " << k << " " << p.colors.size() << " " << fast.narrow << " "
        << old << " " << now << " " << setup << "\n";
    } else {
      int j;
      in >> j;
      vector<Mask> pred;
      for (Mask x; in >> x;)
        pred.push_back(x);
      Parent p(pred);
      Mask lower = 0;
      for (int i = 0; i < j; ++i)
        lower |= p.layers[i];
      Mask prev = j ? p.layers[j - 1] : 0,
           nex = j < (int)p.layers.size() ? p.layers[j] : 0;
      auto pl = places(p, lower);
      shuffle(p.colors.begin(), p.colors.end(), rng);
      int done = 0;
      bool saw[2][4] = {};
      for (auto col : p.colors) {
        vector<uint32_t> A, B;
        for (auto q : pl) {
          unsigned s = allowed(q, col, p.full);
          for (; s; s &= s - 1) {
            Mask x = q.D | (q.J & ~lower) | ((7u ^ __builtin_ctz(s)) << p.m);
            B.push_back(x);
            if (!prev || (prev & q.D))
              A.push_back(x);
          }
        }
        size_t n = A.size(), nb = B.size();
        if (!n)
          continue;
        long double L = multisets(n, 4), U = multisets(nb, 4);
        bool oldLower = L * 15 * (1 << pc(nex)) <= U * 96;
        auto cost = oldLower ? L : U;
        int bin = cost < 100000    ? 0
                  : cost < 650000  ? 1
                  : cost < 3000000 ? 2
                                   : 3;
        if (cost < (large ? 16000000 : 20000) ||
            cost > (large ? 230000000 : 16000000) || saw[oldLower][bin])
          continue;
        saw[oldLower][bin] = true;
        char o[48], f[48];
        auto start = Clock::now();
        if (baseline_adjacent(A.data(), n, B.data(), nb, 9, nex, 4, 4, o, 48))
          abort();
        double old = elapsed(start);
        start = Clock::now();
        if (adjacent_count(A.data(), n, B.data(), nb, 9, nex, 4, 4, f, 48))
          abort();
        double now = elapsed(start);
        if (strcmp(o, f))
          throw runtime_error("pair " + key + " " + o + " " + f);
        auto sub = root / (key + "-" + to_string(done));
        fs::create_directories(sub);
        put(sub, "A", A);
        put(sub, "B", B);
        ofstream meta(sub / "meta");
        meta << "pair " << nex << " " << old << " " << now << " " << o << " "
             << oldLower << " " << bin << "\n";
        if (++done >= draws)
          break;
      }
      fs::remove(dir);
    }
  }
}
