#include "streamed_chain.hpp"
int main() {
  init_model();
  string l;
  while (getline(cin, l)) {
    istringstream s(l);
    int m, h, b;
    Mask a, c, d;
    s >> m >> h >> b >> a >> c >> d;
    vector<Mask> pr(m);
    for (auto &x : pr)
      s >> x;
    Parent p(pr);
    StreamedChain plan(p, h, b);
    cout << Exact(plan.evaluate({a, c, d, 1})) << "\n";
  }
}
