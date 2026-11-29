#define T20_STANDALONE
#include "six_chain.hpp"
#include "streamed_chain.hpp"
int main(int argc, char **argv) {
  if (argc != 3 && argc != 4)
    return 2;
  init_model();
  string line;
  int offset = stoi(argv[2]);
  ifstream input(argv[1]);
  if (!input)
    throw runtime_error("missing cases");
  int id = -1;
  while (getline(input, line)) {
    ++id;
    if (id != offset)
      continue;
    istringstream in(line);
    int m;
    string label;
    in >> label >> m;
    vector<Mask> pred;
    for (Mask x; in >> x;)
      pred.push_back(x);
    Parent p(pred);
    int h = 17 - m;
    mt19937_64 rng(3477 + id);
    for(size_t j=p.colors.size(); j>1; --j) std::swap(p.colors[j-1], p.colors[rng()%j]);
    unique_ptr<ChainPlan> plan;
    unique_ptr<SixChain> small;
    unique_ptr<StreamedChain> stream;
    if (p.ideals.size() <= 512)
      plan = make_unique<ChainPlan>(
          p, h, 5, p.ideals.size() > 320 ? 12000000 : SIZE_MAX);
    if (plan && !plan->budget_exceeded) {
      if (m == 11)
        small = make_unique<SixChain>(*plan);
    } else {
      plan.reset();
      stream = make_unique<StreamedChain>(p, h, 5);
    }
    int n = stream ? 5 : 50, cycles = 0;
    Count checksum = 0;
    double seconds = 0;
    if (argc == 4) {
      cout << "ready" << endl;
      cin >> seconds;
    }
    auto start = chrono::steady_clock::now();
    double wall = 0;
    do {
      checksum = 0;
      for (int k = 0; k < n; ++k) {
        const auto &col = p.colors[k % p.colors.size()];
        checksum ^= small  ? small->evaluate(col)
                    : plan ? plan->evaluate(col)
                           : stream->evaluate(col);
      }
      ++cycles;
      wall =
          chrono::duration<double>(chrono::steady_clock::now() - start).count();
    } while (wall < seconds);
    cout << id << " " << cycles << " " << wall << " " << uint64_t(checksum)
         << " " << uint64_t(checksum >> 64) << "\n";
    return 0;
  }
  return 2;
}
