// Verify the intermediate k=2 range. Input lines are U followed by 40
// exponent lower bounds, in increasing order of odd primes.
// Residue sums on I are taken modulo 2^64. GMP handles the large integers.
#include <algorithm>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using I = uint64_t;
using Z = mpz_class;
using namespace std;
static_assert(numeric_limits<I>::digits == 64 && sizeof(unsigned long) == 8,
              "Use LP64");
static void ensure(bool t) {
  if (!t)
    throw runtime_error("consistency");
}
static int bl(const Z &z) { return int(mpz_sizeinbase(z.get_mpz_t(), 2)); }
static vector<int> primes;
static void start() {
  for (int p = 3; primes.size() < 40; p += 2) {
    bool ok = true;
    for (int d = 2; d < p; d++)
      if (p % d == 0)
        ok = false;
    if (ok)
      primes.push_back(p);
  }
}
// Binary reflected Gray order. At step i>0, bit ctz(i) alone changes,
// from unset to set iff i / lowbit(i) is 1 modulo 4.
template <class Procedure>
static inline bool sign_sums(const I *s, int n, I bias, Procedure visit) {
  for (int i = 0; i < n; i++)
    bias -= s[i];
  if (!visit(bias, 0))
    return false;
  for (unsigned i = 1; i < (1u << n); i++) {
    int j = __builtin_ctz(i);
    I v = 2 * s[j];
    bias += ((i >> j) & 2) ? -v : v;
    if (!visit(bias, i))
      return false;
  }
  return true;
}
static vector<int> linkidx, firstidx;
static vector<I> values;
static I leftwork = 0, rightwork = 0;
static bool separated(const vector<I> &w, I radius) {
  // Negating every sign preserves circular distance, so fix the last sign.
  int d = int(w.size()), l = (d - 1) / 2, r = d - 1 - l;
  ensure(3 <= d && d <= 40);
  int n = 1 << l, shift = 64 - l;
  ensure(radius < (I(1) << (shift - 1)));
  leftwork += n;
  rightwork += (1u << r);
  firstidx.assign(n, -1);
  linkidx.resize(n);
  values.resize(n);
  sign_sums(w.data(), l, 0, [&](I a, unsigned i) {
    int b = int(a >> shift);
    values[i] = a;
    linkidx[i] = firstidx[b];
    firstidx[b] = int(i);
    return true;
  });
  return sign_sums(w.data() + l, r, w.back(), [&](I c, unsigned) {
    // Inspect all buckets intersecting [-c-radius,-c+radius] modulo 2^64.
    int beg = int((-c - radius) >> shift), end = int((-c + radius) >> shift);
    for (int b = beg;; b = (b + 1) & (n - 1)) {
      for (int j = firstidx[b]; j != -1; j = linkidx[j]) {
        I dist = values[j] + c;
        if (dist <= radius || -dist <= radius)
          return false;
      }
      if (b == end)
        break;
    }
    return true;
  });
}
static int extra = 0;

static int leaf(int U, const vector<int> &ex) {
  Z Q = 1;
  vector<Z> q;
  for (int j = 0; j < 40; j++)
    if (ex[j]) {
      Z t;
      mpz_ui_pow_ui(t.get_mpz_t(), primes[j], ex[j]);
      q.push_back(t);
      Q *= t;
      int m = int(q.size());
      if (m < 3 || bl(Q) - 1 < U + m + 16)
        continue;
      vector<I> w;
      for (const Z &n : q) {
        Z a = 2 * (Q / n), inv;
        ensure(mpz_invert(inv.get_mpz_t(), a.get_mpz_t(), n.get_mpz_t()) != 0);
        // Nearest integer to 2^64 * inv / n, taken modulo 2^64.
        Z rounded = ((inv << 64) + n / 2) / n;
        w.push_back(rounded.get_ui());
      }
      Z radius = ((Z(1) << (64 + U - 1)) + Q - 1) / Q + (m + 1) / 2;
      ensure(radius > 0 && bl(radius) < 64);
      if (separated(w, radius.get_ui()))
        return m;
      extra++;
    }
  return -1;
}
static void selftest() {
  // The nearest sum is exactly on the closed boundary or one unit beyond.
  // Place the wrap at zero in the bucket search in both directions.
  const I big = I(1) << 60, edge = 128, step = 64;
  for (I delta : {edge, edge + 1}) {
    ensure(separated({step + delta, big, big + step}, edge) == (delta > edge));
    ensure(separated({step + delta, big, big - step}, edge) == (delta > edge));
  }
  // Verify enumeration and wrap logic against direct signed sums, including
  // wrap endpoints.
  I seed = 29;
  for (int d = 3; d <= 14; d++)
    for (int test = 0; test < 40; test++) {
      vector<I> w;
      for (int i = 0; i < d; i++) {
        seed = seed * 6364136223846793005ULL + 1;
        w.push_back(seed);
      }
      I radius = I(1) << (61 - d);
      if (test % 3 == 0) {
        w.back() = test % 2 ? -radius : radius;
        for (int i = 0; i < d - 1; i++)
          w.back() -= w[i];
      }
      bool ok = true;
      for (int k = 0; k < (1 << d); k++) {
        I s = 0;
        for (int i = 0; i < d; i++)
          s += (k & (1 << i)) ? w[i] : -w[i];
        if (min(s, -s) <= radius)
          ok = false;
      }
      ensure(ok == separated(w, radius));
    }
  leftwork = rightwork = 0;
}
int main(int argc, char **argv) {
  start();
  selftest();
  int shard = argc > 1 ? stoi(argv[1]) : 0,
      total = argc > 2 ? stoi(argv[2]) : 1;
  ensure(0 <= shard && shard < total && total <= 32);
  string line;
  int lines = 0, checked = 0, peak = 0;
  while (getline(cin, line)) {
    int index = lines++;
    if (index % total != shard)
      continue;
    stringstream in(line);
    int U = 0;
    ensure(bool(in >> U) && U >= 101 && U <= 17755);
    vector<int> v(40);
    for (auto &e : v)
      ensure(bool(in >> e) && e >= 0 && e < 2 * (U + 1));
    string rest;
    ensure(!(in >> rest));
    int n = leaf(U, v);
    if (n < 0) {
      cerr << "Unresolved leaf " << index << " " << line << endl;
      return 1;
    }
    peak = max(peak, n);
    ++checked;
  }
  ensure(cin.eof() && !cin.bad() && lines == 13853 &&
         checked == (lines + total - 1 - shard) / total);
  cout << checked << " " << peak << " " << extra << " " << leftwork << " "
       << rightwork << endl;
}
