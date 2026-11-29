#include "../speedups/adjacent_native.cpp"
#include <atomic>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <thread>
#include <vector>
using namespace std;
struct Job {
  int m, mask, a, b;
  vector<unsigned> A, B;
  string answer;
  double mac;
  void run() const {
    char r[48];
    if (adjacent_count(A.data(), A.size(), B.data(), B.size(), m, mask, a, b, r,
                       48) ||
        answer != r)
      abort();
  }
};
int main(int argc, char **argv) {
  if (argc != 3)
    return 2;
  int workers = stoi(argv[2]);
  map<pair<int, int>, vector<Job>> groups;
  for (auto &f : filesystem::directory_iterator(argv[1])) {
    if (f.path().filename().string().rfind("._", 0) == 0) continue;
    ifstream in(f.path());
    Job j;
    int na, nb;
    in >> j.m >> j.mask >> j.a >> j.b >> na >> nb >> j.answer >> j.mac;
    j.A.resize(na);
    j.B.resize(nb);
    for (auto &x : j.A)
      in >> x;
    for (auto &x : j.B)
      in >> x;
    groups[{j.a, j.b}].push_back(j);
  }
  // Sample a representative mix of the remaining adjacent-layer work, by
  // reference CPU time.
  vector<pair<int, int>> sizes;
  vector<double> weight;
  for (auto [k, w] : map<pair<int, int>, double>{{{3, 4}, 8356},
                                                 {{4, 3}, 3890},
                                                 {{3, 5}, 1074},
                                                 {{4, 5}, 2407},
                                                 {{5, 3}, 721},
                                                 {{5, 4}, 2540},
                                                 {{5, 5}, 1398}}) {
    if (!groups.count(k))
      continue;
    sizes.push_back(k);
    weight.push_back(w);
  }
  vector<thread> threads;
  atomic<int> ready{0};
  atomic<bool> go{false};
  vector<double> credits(workers);
  auto start = chrono::steady_clock::now();
  for (int z = 0; z < workers; ++z)
    threads.emplace_back([&, z] {
      mt19937 rng(7809 + z);
      discrete_distribution<int> choose(weight.begin(), weight.end());
      ++ready;
      while (!go)
        this_thread::yield();
      double total = 0;
      while (chrono::duration<double>(chrono::steady_clock::now() - start)
                 .count() < 6) {
        auto &options = groups.at(sizes[choose(rng)]);
        auto &j = options[rng() % options.size()];
        int n = max(1, int(0.025 / j.mac + 0.5));
        for (int i = 0; i < n; ++i)
          j.run();
        total += n * j.mac;
      }
      credits[z] = total;
    });
  while (ready < workers)
    this_thread::yield();
  start = chrono::steady_clock::now();
  go = true;
  for (auto &t : threads)
    t.join();
  double wall =
      chrono::duration<double>(chrono::steady_clock::now() - start).count();
  cout << workers << " workers "
       << accumulate(credits.begin(), credits.end(), 0.0) / wall
       << " effective M4 cores " << wall << " seconds\n";
}
