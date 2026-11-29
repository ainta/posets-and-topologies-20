#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cuda_runtime.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
namespace fs = std::filesystem;
using U64 = unsigned long long;
using I = vector<int>;
using HostWide = __uint128_t;
using Clock = chrono::steady_clock;
struct W {
  U64 lo, hi;
};
__device__ W add_count(W a, W b) {
  auto lo = a.lo + b.lo;
  return {lo, a.hi + b.hi + (lo < a.lo)};
}
__device__ U64 add_count(U64 a, U64 b) { return a + b; }
__device__ unsigned add_count(unsigned a, unsigned b) { return a + b; }
__device__ W times(W a, unsigned k) {
  return {a.lo * k, a.hi * k + __umul64hi(a.lo, (U64)k)};
}
__device__ U64 times(U64 a, unsigned k) { return a * k; }
__device__ unsigned times(unsigned a, unsigned k) { return a * k; }
__device__ W widen(U64 a) { return {a, 0}; }
__device__ W widen(unsigned a) { return {a, 0}; }
__device__ W widen(W a) { return a; }
__device__ W product(U64 a, U64 b) { return {a * b, __umul64hi(a, b)}; }
__device__ W neg(W a) { return {0 - a.lo, ~a.hi + (a.lo == 0)}; }
__device__ U64 p4(unsigned x) {
  U64 s = U64(x) * x;
  return s * s;
}
void ck(cudaError_t e) {
  if (e != cudaSuccess)
    throw runtime_error(cudaGetErrorString(e));
}
template <class T> vector<T> readbin(fs::path p) {
  ifstream f(p, ios::binary | ios::ate);
  if (!f)
    throw runtime_error("missing " + p.string());
  size_t bytes = f.tellg();
  if (bytes % sizeof(T))
    throw runtime_error("bad record");
  vector<T> v(bytes / sizeof(T));
  f.seekg(0);
  f.read((char *)v.data(), bytes);
  if (!f)
    throw runtime_error("short record");
  return v;
}
struct Buf {
  void *p{};
  size_t bytes{};
  void resize(size_t n) {
    if (n <= bytes)
      return;
    if (p)
      ck(cudaFree(p));
    ck(cudaMalloc(&p, n));
    bytes = n;
  }
  ~Buf() {
    if (p)
      cudaFree(p);
  }
  template <class T> T *as() { return (T *)p; }
  template <class T> void set(const vector<T> &v) {
    resize(sizeof(T) * v.size());
    if (!v.empty())
      ck(cudaMemcpy(p, v.data(), sizeof(T) * v.size(), cudaMemcpyHostToDevice));
  }
  Buf() = default;
  Buf(const Buf &) = delete;
  Buf &operator=(const Buf &) = delete;
};
template <class Src, class T>
__global__ void gather(const Src *cur, T *sums, const int *ids,
                       const int *offset, int n, int B) {
  int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n * 7 * B)
    return;
  int u = k / (7 * B), lane = k % (7 * B);
  T acc{};
  for (int i = offset[u]; i < offset[u + 1]; ++i) {
    Src a = cur[ids[i] * 7 * B + lane];
    if constexpr (sizeof(T) == sizeof(W))
      acc = add_count(acc, widen(a));
    else
      acc = add_count(acc, static_cast<T>(a));
  }
  sums[k] = acc;
}
template <class T>
__global__ void advance(const T *sums, T *next, W *tail, const int *offset,
                        const int *arcs, const int *masks, const int *color,
                        const int *factor, int n, int B, bool last) {
  int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n * B)
    return;
  int node = k / B, lane = k % B;
  int D = masks[2 * node], outside = masks[2 * node + 1], lo = 0, hi = 0;
#pragma unroll
  for (int i = 0; i < 3; ++i) {
    auto c = color[3 * lane + i];
    lo |= (bool(c & outside) << i);
    hi |= (!(D & ~c) << i);
  }
  T v[8]{};
#pragma unroll
  for (int s = 1; s < 8; ++s)
    if (!(lo & ~s) && !(s & ~hi)) {
      T acc{};
      for (int e = offset[node]; e < offset[node + 1]; ++e)
        acc = add_count(acc, times(sums[(arcs[2 * e] * 7 + s - 1) * B + lane],
                                   arcs[2 * e + 1]));
      v[s] = acc;
    }
  if (last) {
    W total{};
    for (int s = 1; s < 8; ++s)
      total = add_count(total, widen(v[s]));
    tail[k] = times(total, factor[node]);
  } else {
    v[1] = add_count(v[1], add_count(v[3], add_count(v[5], v[7])));
    v[2] = add_count(v[2], add_count(v[3], add_count(v[6], v[7])));
    v[4] = add_count(v[4], add_count(v[5], add_count(v[6], v[7])));
    v[3] = add_count(v[3], v[7]);
    v[5] = add_count(v[5], v[7]);
    v[6] = add_count(v[6], v[7]);
    for (int s = 1; s < 8; ++s)
      next[(node * 7 + s - 1) * B + lane] = v[s];
  }
}
__global__ void reduce_tail(const W *tail, W *result, int n, int B) {
  int lane = blockIdx.x * blockDim.x + threadIdx.x;
  if (lane >= B)
    return;
  W sum{};
  for (int i = 0; i < n; ++i)
    sum = add_count(sum, tail[i * B + lane]);
  result[lane] = sum;
}
struct Stage {
  Buf src, off, dst, arcs, masks;
  int groups, nodes;
};
int blocks(int n) { return (n + 127) / 128; }
double secs(Clock::time_point x) {
  return chrono::duration<double>(Clock::now() - x).count();
}
void chain(fs::path dir, istream &meta, int repeats, int tile) {
  if (tile < 1 || tile > 1024)
    throw runtime_error("invalid coloring batch size");
  int samples, all, narrow;
  double old, now, prep;
  meta >> samples >> all >> narrow >> old >> now >> prep;
  auto begin = Clock::now();
  auto colors = readbin<int>(dir / "colors.bin");
  auto expect = readbin<W>(dir / "expected.bin");
  array<Stage, 6> stages;
  int maxg = 1, maxn = 1, narrow32 = 0;
  vector<HostWide> counts{1};
  for (int d = 0; d < 6; ++d) {
    auto &s = stages[d];
    auto name = [&](string k) {
      return dir / (to_string(d) + "_" + k + ".bin");
    };
    auto ids = readbin<int>(name("src"));
    s.src.set(ids);
    auto off = readbin<int>(name("offset"));
    s.groups = off.size() - 1;
    s.off.set(off);
    auto nodes = readbin<int>(name("dst"));
    s.nodes = nodes.size() - 1;
    s.dst.set(nodes);
    auto arcs = readbin<int>(name("arcs"));
    s.arcs.set(arcs);
    s.masks.set(readbin<int>(name("masks")));
    if (d == narrow32 && d < narrow) {
      bool fits = true;
      vector<HostWide> group(s.groups), next(s.nodes);
      for (int u = 0; u < s.groups; ++u) {
        for (int k = off[u]; k < off[u + 1]; ++k)
          group[u] += counts[ids[k]];
        fits &= group[u] * (d + 1) * (d + 1) <= UINT32_MAX;
      }
      for (int u = 0; u < s.nodes; ++u) {
        for (int e = nodes[u]; e < nodes[u + 1]; ++e)
          next[u] += group[arcs[2 * e]] * arcs[2 * e + 1];
        fits &= next[u] * (d + 2) * (d + 2) <= UINT32_MAX;
      }
      counts.swap(next);
      if (fits)
        ++narrow32;
    }
    maxg = max(maxg, s.groups);
    maxn = max(maxn, s.nodes);
  }
  Buf factor;
  factor.set(readbin<int>(dir / "factor.bin"));
  size_t free_bytes=0,total_bytes=0;
  ck(cudaMemGetInfo(&free_bytes,&total_bytes));
  size_t per_color = (2ull*maxn+maxg)*7*sizeof(W) + stages[5].nodes*sizeof(W) + 96;
  size_t capacity = min((free_bytes-free_bytes/4)/per_color, size_t(INT32_MAX)/(size_t(7)*max(maxn,maxg)));
  if(capacity==0)throw runtime_error("single coloring exceeds available device workspace");
  const int batch = min(size_t(min(samples,tile)),capacity);
  Buf a, b, sums, tail, out, col, root;
  auto allocate = [&](Buf &x, int n) {
    x.resize(size_t(n) * 7 * batch * sizeof(W));
  };
  allocate(a, maxn);
  allocate(b, maxn);
  allocate(sums, maxg);
  tail.resize(size_t(stages[5].nodes) * batch * sizeof(W));
  out.resize(batch * sizeof(W));
  col.resize(3 * batch * sizeof(int));
  if (narrow32)
    root.set(vector<unsigned>(7 * batch, 1));
  else
    root.set(vector<U64>(7 * batch, 1));
  double setup = secs(begin), wall = 0;
  for (int r = 0; r < repeats + 1; ++r) {
    begin = Clock::now();
    for (int first = 0; first < samples; first += batch) {
      int B = min(batch, samples - first);
      ck(cudaMemcpy(col.p, colors.data() + 3 * first, 3 * B * sizeof(int),
                    cudaMemcpyHostToDevice));
      void *cur = root.p, *dst = a.p;
      for (int d = 0; d < 6; ++d) {
        auto &s = stages[d];
        int g = blocks(s.groups * 7 * B);
        if (d < narrow32) {
          gather<<<g, 128>>>((unsigned *)cur, sums.as<unsigned>(),
                             s.src.as<int>(), s.off.as<int>(), s.groups, B);
          advance<<<blocks(s.nodes * B), 128>>>(
              sums.as<unsigned>(), (unsigned *)dst, tail.as<W>(),
              s.dst.as<int>(), s.arcs.as<int>(), s.masks.as<int>(),
              col.as<int>(), factor.as<int>(), s.nodes, B, d == 5);
        } else if (d < narrow) {
          if (d == narrow32 && narrow32)
            gather<<<g, 128>>>((unsigned *)cur, sums.as<U64>(), s.src.as<int>(),
                               s.off.as<int>(), s.groups, B);
          else
            gather<<<g, 128>>>((U64 *)cur, sums.as<U64>(), s.src.as<int>(),
                               s.off.as<int>(), s.groups, B);
          advance<<<blocks(s.nodes * B), 128>>>(
              sums.as<U64>(), (U64 *)dst, tail.as<W>(), s.dst.as<int>(),
              s.arcs.as<int>(), s.masks.as<int>(), col.as<int>(),
              factor.as<int>(), s.nodes, B, d == 5);
        } else {
          if (d == narrow32 && narrow32)
            gather<<<g, 128>>>((unsigned *)cur, sums.as<W>(), s.src.as<int>(),
                               s.off.as<int>(), s.groups, B);
          else if (d == narrow)
            gather<<<g, 128>>>((U64 *)cur, sums.as<W>(), s.src.as<int>(),
                               s.off.as<int>(), s.groups, B);
          else
            gather<<<g, 128>>>((W *)cur, sums.as<W>(), s.src.as<int>(),
                               s.off.as<int>(), s.groups, B);
          advance<<<blocks(s.nodes * B), 128>>>(
              sums.as<W>(), (W *)dst, tail.as<W>(), s.dst.as<int>(),
              s.arcs.as<int>(), s.masks.as<int>(), col.as<int>(),
              factor.as<int>(), s.nodes, B, d == 5);
        }
        cur = dst;
        dst = dst == a.p ? b.p : a.p;
      }
      reduce_tail<<<blocks(B), 128>>>(tail.as<W>(), out.as<W>(),
                                      stages[5].nodes, B);
      vector<W> result(B);
      ck(cudaMemcpy(result.data(), out.p, B * sizeof(W),
                    cudaMemcpyDeviceToHost));
      for (int i = 0; i < B; ++i)
        if (result[i].lo != expect[i + first].lo ||
            result[i].hi != expect[i + first].hi)
          throw runtime_error("chain disagreement " + dir.string());
    }
    if (r)
      wall += secs(begin);
  }
  cout << dir.filename().string() << " chain " << samples << " " << all << " "
       << old << " " << now << " " << wall / repeats << " " << setup << " "
       << prep << "\n"
       << flush;
}
__device__ void four_prefix(const unsigned *x, int n, const unsigned *f,
                            bool lower, W *out, int idx, int cache_threshold) {
  int j = int((sqrt(8.0 * idx + 1) - 1) * 0.5);
  int i = idx - j * (j + 1) / 2;
  int rank = threadIdx.x, warp = rank >> 5, lane = rank & 31;
  unsigned A = x[i], B = x[j], ab = A | B,
           base = f[0] + f[A] + f[B] + f[ab] - (lower ? f[0] : 0);
  extern __shared__ unsigned cache[];
  const bool cached = cache_threshold > 0 && n - j >= cache_threshold;
  if (cached) {
    for (unsigned t = rank; t < 4096; t += blockDim.x)
      cache[t] = f[t] + f[t | A] + f[t | B] + f[t | ab];
    __syncthreads();
  }
  W sum{};
  if (!lower && rank == 0) {
    const U64 q = n;
    sum = product(p4(base), U64(i == j ? 1 : 2) * 6 * q * q);
    if (i == j)
      sum = add_count(sum, neg(product(p4(f[0] + f[A]), 4 * q * q * q)));
    if (i == 0 && j == 0)
      sum = add_count(sum, product(p4(f[0]), q * q * q * q));
  }
  for (int k = j + warp; k < n; k += blockDim.x / 32) {
    unsigned C = x[k], ac = A | C, bc = B | C, abc = ab | C;
    unsigned prefix =
        base + (cached ? cache[C] : f[C] + f[ac] + f[bc] + f[abc]);
    int rep = i == k ? 3 : (j == k ? 2 : 1),
        mult = i == k ? 1 : ((i == j || j == k) ? 3 : 6);
    if (!lower && lane == 0)
      sum = add_count(sum, neg(product(p4(prefix), U64(4) * n * mult)));
    for (int l = k + lane; l < n; l += 32) {
      unsigned d = x[l];
      unsigned y =
          prefix + (cached ? cache[d] + cache[C | d]
                           : f[d] + f[A | d] + f[B | d] + f[ab | d] + f[C | d] +
                                 f[ac | d] + f[bc | d] + f[abc | d]);
      sum = add_count(sum,
                      product(p4(y), l == k ? 4 * mult / (rep + 1) : 4 * mult));
    }
  }
  __shared__ W buf[128];
  buf[rank] = sum;
  __syncthreads();
  for (int stride = 64; stride; stride /= 2) {
    if (rank < stride)
      buf[rank] = add_count(buf[rank], buf[rank + stride]);
    __syncthreads();
  }
  if (!rank)
    out[idx] = buf[0];
}
__global__ void four(const unsigned *x, int n, const unsigned *f, bool lower,
                     W *out) {
  four_prefix(x, n, f, lower, out, blockIdx.x, 0);
}
HostWide parse(string s) {
  HostWide n = 0;
  for (char c : s)
    n = n * 10 + c - '0';
  return n;
}
long double choices(int n) {
  return (long double)n * (n + 1) * (n + 2) * (n + 3) / 24;
}
#include "packed_four.cuh"
void pairjob(fs::path dir, istream &meta, int repeats, int pack_mode) {
  unsigned next;
  double old, now;
  string answer;
  int ori, bin;
  meta >> next >> old >> now >> answer >> ori >> bin;
  auto A = readbin<unsigned>(dir / "A.bin"),
       B = readbin<unsigned>(dir / "B.bin");
  Buf types, query, output;
  if (pack_mode >= 0) {
    PackedFour packed;
    double wall = 0;
    for (int r = 0; r <= repeats; ++r) {
      auto start = Clock::now();
      auto value = packed.run(A, B, next, pack_mode);
      if (value != parse(answer))
        throw runtime_error("fused pair disagreement " + dir.string());
      if (r)
        wall += secs(start);
    }
    cout << dir.filename().string() << " pair 1 1 " << old << " " << now << " "
         << wall / repeats << " 0 0\n"
         << flush;
    return;
  }
  double wall = 0;
  for (int round = 0; round < repeats + 1; ++round) {
    auto begin = Clock::now();
    const int size = 4096, full = size - 1;
    vector<unsigned> tab(size), f(size), c;
    long double lw = choices(A.size()) * (1 << __builtin_popcount(next)),
                uw = 0;
    for (unsigned mask = next;; mask = (mask - 1) & next) {
      int n = 0;
      for (auto v : B)
        n += (v & mask) == mask;
      uw += choices(n);
      if (!mask)
        break;
    }
    bool lower = lw <= uw;
    for (auto x : lower ? B : A)
      ++tab[lower ? x : full ^ x];
    for (int bit = 1; bit < size; bit <<= 1)
      for (int i = 0; i < size; i += bit * 2)
        for (int k = i; k < i + bit; ++k)
          tab[k] += tab[k + bit];
    HostWide total = 0;
    for (unsigned mask = next;; mask = (mask - 1) & next) {
      if (lower) {
        c = A;
        for (int t = 0; t < size; ++t)
          f[t] = tab[t | mask];
      } else {
        c.clear();
        for (auto x : B)
          if ((x & mask) == mask)
            c.push_back(full ^ x);
      }
      if (c.size()) {
        int count = c.size() * (c.size() + 1) / 2;
        types.set(c);
        query.set(lower ? f : tab);
        output.resize(count * sizeof(W));
        four<<<count, 128>>>(types.as<unsigned>(), c.size(),
                             query.as<unsigned>(), lower, output.as<W>());
        vector<W> pp(count);
        ck(cudaMemcpy(pp.data(), output.p, count * sizeof(W),
                      cudaMemcpyDeviceToHost));
        HostWide ss = 0;
        for (auto t : pp)
          ss += (HostWide(t.hi) << 64) | t.lo;
        total += __builtin_parity(mask) ? -ss : ss;
      }
      if (!mask)
        break;
    }
    if (total != parse(answer))
      throw runtime_error("pair disagreement " + dir.string());
    if (round)
      wall += secs(begin);
  }
  cout << dir.filename().string() << " pair 1 1 " << old << " " << now << " "
       << wall / repeats << " 0 0\n"
       << flush;
}
int main(int argc, char **argv) {
  try {
    if (argc < 2)
      return 2;
    cudaDeviceProp p;
    ck(cudaGetDeviceProperties(&p, 0));
    cerr << p.name << " " << p.totalGlobalMem << " bytes\n";
    int repeat = argc > 2 ? stoi(argv[2]) : 3;
    vector<fs::path> dirs;
    for (auto &e : fs::directory_iterator(argv[1]))
      if (fs::exists(e.path() / "meta"))
        dirs.push_back(e.path());
    sort(dirs.begin(), dirs.end());
    for (auto dir : dirs) {
      ifstream f(dir / "meta");
      string kind;
      f >> kind;
      if (kind == "chain")
        chain(dir, f, repeat, argc > 3 ? stoi(argv[3]) : 1024);
      else
        pairjob(dir, f, repeat, argc > 4 ? stoi(argv[4]) : 96);
    }
  } catch (const exception &e) {
    cerr << e.what() << "\n";
    return 1;
  }
}
