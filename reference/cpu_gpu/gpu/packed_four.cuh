// One descriptor per inclusion-exclusion term. All terms for this coloring
// are uploaded and launched together. Only the reduced 128-bit counts return.
struct FourTerm {
  int start, count, first, end, orientation, minus;
};
__global__ void packed_four(const unsigned *choices, const unsigned *tables,
                            const FourTerm *terms, int total, W *out,
                            int cache_threshold) {
  int id = blockIdx.x, lo = 0, hi = total;
  while (lo + 1 < hi) {
    int m = (lo + hi) / 2;
    if (terms[m].first <= id)
      lo = m;
    else
      hi = m;
  }
  auto v = terms[lo];
  four_prefix(choices + v.start, v.count, tables + 4096 * lo, v.orientation,
              out + v.first, id - v.first, cache_threshold);
}
__global__ void reduce_four(const W *blocks, const FourTerm *terms, W *out) {
  int term = blockIdx.x, rank = threadIdx.x;
  auto v = terms[term];
  W sum{};
  for (int i = v.first + rank; i < v.end; i += blockDim.x)
    sum = add_count(sum, blocks[i]);
  __shared__ W s[128];
  s[rank] = sum;
  __syncthreads();
  for (int k = 64; k; k /= 2) {
    if (rank < k)
      s[rank] = add_count(s[rank], s[rank + k]);
    __syncthreads();
  }
  if (!rank)
    out[term] = v.minus ? neg(s[0]) : s[0];
}
struct PackedFour {
  Buf ch, tb, tm, out, partial;
  HostWide run(const vector<unsigned> &A, const vector<unsigned> &B,
               unsigned next, int cache_threshold) {
    constexpr int size = 4096, full = size - 1;
    long double lw = choices(A.size()) * (1 << __builtin_popcount(next)),
                uw = 0;
    for (unsigned m = next;; m = (m - 1) & next) {
      int n = 0;
      for (auto x : B)
        n += (x & m) == m;
      uw += choices(n);
      if (!m)
        break;
    }
    bool lower = lw <= uw;
    vector<unsigned> f(size), flat, table;
    for (auto x : lower ? B : A)
      ++f[lower ? x : full ^ x];
    for (int bit = 1; bit < size; bit *= 2)
      for (int base = 0; base < size; base += 2 * bit)
        for (int i = base; i < base + bit; ++i)
          f[i] += f[i + bit];
    vector<FourTerm> terms;
    int end = 0;
    for (unsigned m = next;; m = (m - 1) & next) {
      int offset = flat.size();
      if (lower)
        flat.insert(flat.end(), A.begin(), A.end());
      else
        for (auto x : B)
          if ((x & m) == m)
            flat.push_back(full ^ x);
      int n = flat.size() - offset;
      if (n) {
        const int start = end;
        end += n * (n + 1) / 2;
        terms.push_back({offset, n, start, end, lower, __builtin_parity(m)});
        if (lower)
          for (int t = 0; t < size; ++t)
            table.push_back(f[t | m]);
        else
          table.insert(table.end(), f.begin(), f.end());
      }
      if (!m)
        break;
    }
    if (terms.empty())
      return 0;
    ch.set(flat);
    tb.set(table);
    tm.set(terms);
    partial.resize(size_t(end) * sizeof(W));
    out.resize(terms.size() * sizeof(W));
    const size_t shared_bytes = cache_threshold>0 ? size*sizeof(unsigned) : 0;
    packed_four<<<end,128,shared_bytes>>>(ch.as<unsigned>(),tb.as<unsigned>(),tm.as<FourTerm>(),terms.size(),partial.as<W>(),cache_threshold);
    reduce_four<<<terms.size(),128>>>(partial.as<W>(),tm.as<FourTerm>(),out.as<W>());
    vector<W> host(terms.size());
    ck(cudaMemcpy(host.data(), out.p, host.size() * sizeof(W),
                  cudaMemcpyDeviceToHost));
    HostWide sum = 0;
    for (auto v : host)
      sum += (HostWide(v.hi) << 64) | v.lo;
    return sum;
  }
};
