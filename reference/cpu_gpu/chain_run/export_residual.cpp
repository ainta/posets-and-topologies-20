#include "../speedups/adjacent_native.cpp"
#include "model.hpp"
#include <filesystem>
using namespace std;
int main(int argc, char **argv) {
  if (argc != 2)
    return 2;
  init_model();
  string line;
  int idx = 0;
  filesystem::create_directories(argv[1]);
  while (getline(cin, line)) {
    istringstream in(line);
    int a, b, j;
    Coloring col{};
    in >> a >> b >> j >> col.A >> col.B >> col.D;
    if (a == 4 && b == 4)
      continue;
    vector<Mask> pr;
    for (Mask x; in >> x;)
      pr.push_back(x);
    Parent p(pr);
    Mask lower = 0;
    for (int i = 0; i < j; ++i)
      lower |= p.layers[i];
    Mask prev = j ? p.layers[j - 1] : 0,
         nex = j < (int)p.layers.size() ? p.layers[j] : 0;
    vector<Mask> A, B;
    for (auto q : places(p, lower))
      for (unsigned s = allowed(q, col, p.full); s; s &= s - 1) {
        Mask v = q.D | (q.J & ~lower) | ((7u ^ __builtin_ctz(s)) << p.m);
        B.push_back(v);
        if (!prev || (prev & q.D))
          A.push_back(v);
      }
    char out[48];
    double seconds = 0;
    int iterations = 0;
    auto start = chrono::steady_clock::now();
    do {
      if (adjacent_count(A.data(), A.size(), B.data(), B.size(), p.m, nex, a, b,
                         out, 48))
        abort();
      ++iterations;
      seconds =
          chrono::duration<double>(chrono::steady_clock::now() - start).count();
    } while (seconds < 0.055);
    ofstream f(filesystem::path(argv[1]) / (to_string(idx++) + ".txt"));
    f.precision(12);
    f << p.m << " " << nex << " " << a << " " << b << " " << A.size() << " "
      << B.size() << " " << out << " " << seconds / iterations << "\n";
    for (auto x : A)
      f << x << " ";
    f << "\n";
    for (auto x : B)
      f << x << " ";
    f << "\n";
  }
}
