#include "six_chain.hpp"
int main(int argc, char **argv) {
  init_model();
  mt19937_64 rng(764012);
  string line;
  int draws = argc > 1 ? stoi(argv[1]) : 12;
  while (getline(cin, line)) {
    istringstream in(line);
    int b, g, id;
    in >> b >> g >> id;
    vector<Mask> pr;
    for (Mask x; in >> x;)
      pr.push_back(x);
    auto start = clock();
    Parent p(pr);
    ChainPlan plan(p, 6, 5, p.ideals.size() > 320 ? 12000000 : SIZE_MAX);
    if (plan.budget_exceeded) {
      cout << b << " " << g << " " << id << " 0 0 0 0 0 0\n";
      continue;
    }
    SixChain fast(plan);
    double prep = double(clock() - start) / CLOCKS_PER_SEC;
    shuffle(p.colors.begin(), p.colors.end(), rng);
    size_t k = min(p.colors.size(), size_t(draws));
    vector<Count> old(k), now(k);
    double a = 0, z = 0;
    for (int pass = 0; pass < 4; ++pass) {
      bool use_new = ((pass == 0 || pass == 3) == (id % 2 == 1));
      start = clock();
      for (size_t i = 0; i < k; ++i)
        (use_new ? now[i] : old[i]) =
            use_new ? fast.evaluate(p.colors[i]) : plan.evaluate(p.colors[i]);
      (use_new ? z : a) += double(clock() - start) / CLOCKS_PER_SEC;
    }
    if (now != old)
      throw runtime_error("chain count mismatch");
    cout << b << " " << g << " " << id << " " << fast.narrow << " "
         << p.colors.size() << " " << k << " " << prep << " " << a / 2 << " "
         << z / 2 << "\n"
         << flush;
  }
}
