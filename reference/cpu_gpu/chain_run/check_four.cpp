#include "../speedups/adjacent_native.cpp"
#include <iostream>
#include <random>
#include <stdexcept>
extern "C" int baseline_adjacent(const uint32_t *, int, const uint32_t *, int,
                                 int, uint32_t, int, int, char *, int);
int main() {
  std::mt19937 rng(40373);
  for (int trial = 0; trial < 800; ++trial) {
    int m = trial % 10, na = rng() % std::min(16, 1 + (7 << m)),
        nb = rng() % std::min(16, 1 + (7 << m));
    uint32_t full = (1u << (m + 3)) - 1, next = rng() & ((1u << m) - 1);
    while (__builtin_popcount(next) > 5)
      next &= next - 1;
    std::vector<uint32_t> a(na), b(nb);
    for (auto &x : a)
      x = rng() & full;
    for (auto &x : b)
      x = rng() & full;
    char ref[48], got[48];
    if (baseline_adjacent(a.data(), na, b.data(), nb, m, next, 4, 4, ref, 48) ||
        adjacent_count(a.data(), na, b.data(), nb, m, next, 4, 4, got, 48) ||
        std::strcmp(ref, got))
      throw std::runtime_error("four-layer disagreement");
  }
  std::cout << "800 four-by-four edge and random cases matched.\n";
}
