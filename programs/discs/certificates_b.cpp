// certificates_b.cpp   usage: certificates_b n p q typesfile certfile [open]
// Second checker of the certificates of Lemma 9, for r0 = p/q; shares no code with certificates_a.py or
// make_certificates.cpp. Numbers above 2^58 are refused, so nothing overflows; the certificate for the last type has
// longer numbers and is checked by certificates_a.py and certificates_c.py.
// The type is rebuilt from its word as a table edge -> two third vertices. Forces are taken in Cartesian form:
// y = a e1 + b e2 = (X/2, Z sqrt(3)/2), X = 2a+b, Z = b, |y| = sqrt(X^2+3Z^2)/2. Each condition is tested as a scalar
// product: at a point on a side the sum of the y must be orthogonal to the side; at each disc and each free point it is
// 0. open: line number of the one type that may be without a certificate.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
typedef __int128 I;
typedef long long ll;
typedef unsigned __int128 U;
struct V {
  I x = 0, z = 0;
};
static I root_up(I s) {
  if (s == 0) return 0;
  I lo = 0, hi = (I)1 << 63;
  while (hi - lo > 1) {
    I m = (lo + hi) / 2;
    if (m * m < s)
      lo = m;
    else
      hi = m;
  }
  return hi;
}
static bool rebuild(
    const std::string &w, int n,
    std::vector<std::vector<int>> &F) { // faces with a queue of edges; the word gives the third vertex on the free side
  std::map<std::pair<int, int>, std::vector<int>> side;
  auto add = [&](int a, int b, int c) {
    for (auto e : {std::make_pair(a, b), std::make_pair(a, c), std::make_pair(b, c)}) {
      auto k = e.first < e.second ? e : std::make_pair(e.second, e.first);
      side[k].push_back(a + b + c - e.first - e.second);
    }
  };
  add(0, 1, 2);
  std::vector<std::pair<int, int>> Q{{0, 1}, {0, 2}, {1, 2}};
  size_t u = 0;
  int next = 3;
  F.clear();
  for (size_t i = 0; i < Q.size(); i++) {
    int a = Q[i].first, b = Q[i].second;
    auto &s = side[{std::min(a, b), std::max(a, b)}];
    if (s.size() == 2) continue;
    if (s.size() != 1 || u >= w.size()) return false;
    int c = w[u++] - 'a';
    if (c < 0 || c > next || c == a || c == b || c == s[0]) return false;
    if (c == next) next++;
    add(a, b, c);
    F.push_back({a, b, c});
    Q.push_back({a, c});
    Q.push_back({b, c});
  }
  if (u != w.size() || next != n + 3 || (int)F.size() != 2 * n + 1 || (int)side.size() != 3 * (n + 1)) return false;
  for (auto &s : side)
    if (s.second.size() != 2 || s.second[0] == s.second[1]) return false;
  // Euler: V - E + F = (n+3) - 3(n+1) + (2n+2) = 2; every vertex must have one cycle of faces
  for (int v = 0; v < next; v++) {
    std::map<int, std::vector<int>> nb;
    for (auto &s : side)
      if (s.first.first == v || s.first.second == v) {
        int o = s.first.first + s.first.second - v;
        nb[o] = s.second;
      }
    int st = nb.begin()->first, pr = -1, cu = st;
    size_t len = 0;
    do {
      int nx = nb[cu][0] == pr ? nb[cu][1] : nb[cu][0];
      pr = cu;
      cu = nx;
      len++;
    } while (cu != st && len <= nb.size());
    if (len != nb.size()) return false;
  }
  return true;
}
int main(int c, char **v) {
  if (c < 6) return 2;
  int n = atoi(v[1]);
  ll p = atoll(v[2]), q = atoll(v[3]);
  std::vector<std::string> T;
  {
    std::ifstream f(v[4]);
    std::string l;
    while (getline(f, l)) T.push_back(l.substr(0, l.find(' ')));
  }
  std::set<std::string> uniq(T.begin(), T.end());
  bool ok = uniq.size() == T.size();
  std::vector<char> have(T.size(), 0);
  long good = 0, wrong = 0;
  double cpu = clock();
  {
    const I P = p, Q = q;
    std::ifstream f(v[5]);
    std::string l;
    while (getline(f, l)) {
      std::istringstream s(l);
      size_t i;
      if (!(s >> i) || i >= T.size() || have[i]) {
        wrong++;
        continue;
      }
      std::vector<std::vector<int>> F;
      bool fine = rebuild(T[i], n, F);
      std::vector<V> disc(n + 3);
      I num = 0, den = 0;
      ll a, b;
      if (fine)
        for (auto &f3 : F) {
          V t;
          std::set<int> sd;
          for (int x : f3) {
            if (x < 3) {
              sd.insert(x);
              continue;
            }
            if (!(s >> a >> b) || llabs(a) > (1LL << 58) || llabs(b) > (1LL << 58)) {
              fine = false;
              break;
            }
            V y;
            y.x = (I)2 * a + b;
            y.z = b;
            t.x += y.x;
            t.z += y.z;
            disc[x].x += y.x;
            disc[x].z += y.z;
            den += root_up(y.x * y.x + 3 * y.z * y.z);
          } // 2|y|
          if (!fine) break;
          if (sd.size() == 2) {
            if (!sd.count(0))
              num += t.x + 3 * t.z;
            else if (!sd.count(1))
              num += 2 * t.x;
          } // 4 y.b at (1/2, sqrt3/2), at (1,0)
          else if (sd.size() == 1) {
            int k = *sd.begin();
            if (k == 0 && t.x != 0) fine = false;
            if (k == 1 && t.x + 3 * t.z != 0) fine = false;
            if (k == 2) {
              if (-t.x + 3 * t.z != 0) fine = false;
              num += 2 * t.x;
            }
          } else if (t.x != 0 || t.z != 0)
            fine = false;
        }
      std::string rest;
      if (s >> rest) fine = false;
      for (auto &d : disc)
        if (d.x != 0 || d.z != 0) fine = false;
      if (fine && !(num * Q > 2 * P * den)) fine = false;
      if (!fine) {
        wrong++;
        continue;
      }
      have[i] = 1;
      good++;
    }
  }
  long miss = 0, open = c > 6 ? atol(v[6]) : -1; // open: line number of the one type that may be without a certificate
  for (size_t i = 0; i < have.size(); i++) miss += !have[i] && (long)i != open;
  if (open >= 0 && ((size_t)open >= have.size() || have[open])) miss++; // the declared open type must really be open
  ok = ok && !wrong && !miss;
  printf("certificates_b n %d types %zu certificates for r0 = %lld/%lld: %ld, wrong %ld, missing %ld | %.0f s\n", n,
         T.size(), p, q, good, wrong, miss, (clock() - cpu) / CLOCKS_PER_SEC);
  if (!ok)
    printf("NOT PROVED (certificates_b)\n");
  else if (open >= 0)
    printf("VERIFIED (certificates_b): all types for %d discs except line %ld have radius > r0\n", n, open);
  else
    printf("VERIFIED (certificates_b): all types for %d discs have radius > r0\n", n);
  return !ok;
}
