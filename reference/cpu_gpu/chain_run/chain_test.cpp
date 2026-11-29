#include "chain.hpp"
int main() {
  init_model();
  string l;
  while (getline(cin, l)) {
    istringstream in(l);
    int m, h, b;
    Mask a, c, d;
    in >> m >> h >> b >> a >> c >> d;
    vector<Mask> pred(m);
    for (auto &x : pred)
      in >> x;
    Parent p(pred);
    ChainPlan plan(p, h, b);
    cout << Exact(plan.evaluate({a, c, d, 1})) << "\n";
  }
}
