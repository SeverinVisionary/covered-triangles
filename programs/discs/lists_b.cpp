// lists_b.cpp   usage: lists_b n p q threads outfile
// Second program for the list of types; same output as lists_a.cpp, no shared code.
// Differences: the numbers of inner vertices are not distributed in advance (a hole may get any number, only the total
// is limited), so all sizes m <= n are counted at the same time, each against Tutte's number. Holes are treated oldest
// first, from their last edge. Lemma 10 is applied to chains of discs: a path of 2d rods is a chain of d discs that are
// neighbours in the triangulation.
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <string>
#include <thread>
#include <vector>
typedef std::vector<int8_t> Cyc;
int n;
long long p, q;
int needSide, needCorner; // least number of discs in a chain that is not excluded
struct Rec {
  uint32_t nb[17] = {6, 5, 3};
  int8_t f[32][3];
  int nf = 0, v = 3;
  std::vector<Cyc> holes;
  size_t first = 0;
  long long cnt[17] = {0}, kept = 0, orb = 0;
  std::vector<std::string> out;
  long tick = 0;
  int mine, of;
};
static int third(const Rec &r, int x, int y, int not_) {
  for (int i = 0; i < r.nf; i++) {
    int s = -1, k = 0;
    for (int j = 0; j < 3; j++) {
      int u = r.f[i][j];
      if (u == x || u == y)
        k++;
      else
        s = u;
    }
    if (k == 2 && s != not_) return s;
  }
  return 3 - x - y;
} // only ABC is not in the list
static std::string name(const Rec &r, int a, int b, int c) {
  int id[17];
  std::fill(id, id + 17, -1);
  id[a] = 0;
  id[b] = 1;
  id[c] = 2;
  int k = 3;
  struct E {
    int x, y, from;
  };
  std::vector<E> todo{{a, b, c}, {a, c, b}, {b, c, a}};
  std::vector<uint32_t> done{(1u << a) | (1u << b) | (1u << c)};
  std::string w;
  for (size_t i = 0; i < todo.size(); i++) {
    E e = todo[i];
    int z = third(r, e.x, e.y, e.from);
    uint32_t m = (1u << e.x) | (1u << e.y) | (1u << z);
    if (std::find(done.begin(), done.end(), m) != done.end()) continue;
    done.push_back(m);
    if (id[z] < 0) id[z] = k++;
    w.push_back((char)(97 + id[z]));
    todo.push_back({e.x, z, e.y});
    todo.push_back({e.y, z, e.x});
  }
  return w;
}
static bool open_(const Rec &r) {
  int cor[3] = {-1, -1, -1};
  for (int i = 0; i < r.nf; i++) {
    int s = 0, d = -1, k = 0;
    for (int j = 0; j < 3; j++) {
      int u = r.f[i][j];
      if (u < 3) {
        s += u;
        k++;
      } else
        d = u;
    }
    if (k == 2) cor[3 - s] = d;
  } // cor[Z]: the disc at the corner opposite to side Z
  for (int Z = 0; Z < 3; Z++) {
    uint32_t ball = 1u << cor[Z];
    for (int d = 1; d < std::max(needSide, needCorner); d++) { // ball: discs reached by chains of at most d discs
      if (d < needSide && (ball & r.nb[Z])) return false;
      if (d < needCorner && ((ball >> cor[(Z + 1) % 3] & 1) || (ball >> cor[(Z + 2) % 3] & 1))) return false;
      uint32_t g = ball;
      for (uint32_t t = ball; t; t &= t - 1) g |= r.nb[__builtin_ctz(t)];
      ball = g & ~7u;
    }
  }
  return true;
}
static void rec(Rec &r) {
  if (r.first == r.holes.size()) {
    r.cnt[r.v - 3]++;
    if (r.v != n + 3 || !open_(r)) return;
    r.kept++;
    std::string s[6] = {name(r, 0, 1, 2), name(r, 0, 2, 1), name(r, 1, 0, 2),
                        name(r, 1, 2, 0), name(r, 2, 0, 1), name(r, 2, 1, 0)};
    std::string me = s[0];
    std::sort(s, s + 6);
    if (s[0] != me) return;
    int k = (int)(std::unique(s, s + 6) - s);
    r.orb += k;
    r.out.push_back(me + " " + std::to_string(k));
    return;
  }
  if (r.nf == 7 && r.tick++ % r.of != r.mine) return;
  Cyc h = r.holes[r.first++];
  int k = (int)h.size(), x = h[k - 1], y = h[0];
  r.nf++;
  int8_t *F = r.f[r.nf - 1];
  F[0] = (int8_t)x;
  F[1] = (int8_t)y; // root edge xy
  if (r.v < n + 3) {
    int z = r.v++;
    r.nb[z] = (1u << x) | (1u << y);
    r.nb[x] |= 1u << z;
    r.nb[y] |= 1u << z;
    F[2] = (int8_t)z;
    Cyc g = h;
    g.push_back((int8_t)z);
    r.holes.push_back(g);
    rec(r);
    r.holes.pop_back();
    r.nb[x] &= ~(1u << z);
    r.nb[y] &= ~(1u << z);
    r.nb[z] = 0;
    r.v--;
  }
  for (int j = 1; j < k - 1; j++) {
    int z = h[j];
    bool ny = j > 1, nx = j < k - 2;
    if (ny && (r.nb[y] >> z & 1)) continue;
    if (nx && (r.nb[x] >> z & 1)) continue;
    uint32_t kx = r.nb[x], ky = r.nb[y], kz = r.nb[z];
    r.nb[x] |= 1u << z;
    r.nb[y] |= 1u << z;
    r.nb[z] |= (1u << x) | (1u << y);
    F[2] = (int8_t)z;
    size_t s = r.holes.size();
    if (ny) r.holes.emplace_back(h.begin(), h.begin() + j + 1);
    if (nx) r.holes.emplace_back(h.begin() + j, h.end());
    rec(r);
    r.holes.resize(s);
    r.nb[x] = kx;
    r.nb[y] = ky;
    r.nb[z] = kz;
  }
  r.nf--;
  r.first--;
}
int main(int c, char **v) {
  if (c != 6) return 1;
  n = atoi(v[1]);
  p = atoll(v[2]);
  q = atoll(v[3]);
  int T = atoi(v[4]);
  if (n > 14) return 1;
  needSide = needCorner = 1;
  while (16LL * needSide * needSide * p * p < 3 * q * q) needSide++;
  while (2LL * needCorner * p < q) needCorner++;
  int S = n < 4 ? 1 : 200;
  std::atomic<int> nx{0};
  std::mutex mu;
  long long cnt[17] = {0}, kept = 0, orb = 0;
  std::vector<std::string> all;
  std::vector<std::thread> t;
  for (int i = 0; i < T; i++)
    t.emplace_back([&] {
      for (int s; (s = nx++) < S;) {
        Rec r;
        r.mine = s;
        r.of = S;
        r.holes.reserve(64);
        r.holes.push_back({0, 1, 2});
        rec(r);
        std::lock_guard<std::mutex> g(mu);
        for (int m = 0; m <= n; m++)
          if (m > 3 || s == 0 || S == 1) cnt[m] += r.cnt[m];
        kept += r.kept;
        orb += r.orb;
        all.insert(all.end(), r.out.begin(), r.out.end());
      }
    });
  for (auto &x : t) x.join();
  std::sort(all.begin(), all.end());
  FILE *o = fopen(v[5], "w");
  for (auto &s : all) fprintf(o, "%s\n", s.c_str());
  fclose(o);
  bool ok = orb == kept;
  for (int m = 1; m <= n; m++) {
    __int128 t = 2;
    std::vector<int> den;
    for (int i = 1; i <= m + 1; i++) den.push_back(i); // 2(4m+1)!/((m+1)!(3m+2)!) = 2 * prod_{i=3m+3}^{4m+1} i / (m+1)!
    for (int i = 3 * m + 3; i <= 4 * m + 1; i++) {
      t *= i;
      for (int &d : den)
        if (d > 1 && t % d == 0) {
          t /= d;
          d = 1;
        }
    }
    for (int d : den) {
      if (t % d) ok = false;
      t /= d;
    }
    if ((long long)t != cnt[m]) {
      ok = false;
      printf("size %d: counted %lld, Tutte %lld\n", m, cnt[m], (long long)t);
    }
  }
  printf("lists_b n %d r0 %lld/%lld chains of at least %d (side) %d (corner) discs, rooted %lld (all sizes up to n "
         "checked) kept %lld classes %zu %s\n",
         n, p, q, needSide, needCorner, cnt[n], kept, all.size(), ok ? "OK" : "FAILED");
  return !ok;
}
