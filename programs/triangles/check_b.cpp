// Checker B (integers only).  Shares no code with checker A.  Same input files.
// Upper bound: branch and bound over point SETS.  A set is kept only while some orientation, taken from a pair of
// points, still encloses it in a triangle of side < 1.  Coordinates are X = 2i+j, Y = j (real position X/2, Y*sqrt3/2).
// Coverings: the tiles are cut off the big triangle as polygons and nothing may remain.   Usage: check_b TABLE [a/b]
// [n]   or   check_b covering [FILE]
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
typedef long long ll;
typedef pair<ll, ll> pt;
static void need(bool c, const char *s) {
  if (!c) {
    printf("B STOP: %s\n", s);
    exit(2);
  }
}
struct Dir {
  vector<array<ll, 3>> g;
  ll cap;
}; // g = three support functions per point, cap = largest allowed sum
struct Live {
  int d;
  array<ll, 3> m;
}; // orientation still possible, with current maxima
static vector<Dir> D;
static vector<ll> wt;
static ll best, nodes;
static bool add(const vector<Live> &a, int p, vector<Live> &out) {
  out.clear();
  for (const Live &l : a) {
    Live k = l;
    ll s = 0;
    for (int t = 0; t < 3; t++) {
      k.m[t] = max(k.m[t], D[l.d].g[p][t]);
      s += k.m[t];
    }
    if (s <= D[l.d].cap) out.push_back(k);
  }
  return !out.empty();
}
static void grow(const vector<Live> &live, const vector<int> &cand,
                 ll w) { // live encloses the current set, of weight w
  nodes++;
  best = max(best, w);
  vector<int> c;
  vector<vector<Live>> next;
  ll rest = 0;
  vector<Live> t;
  for (int p : cand)
    if (add(live, p, t)) {
      c.push_back(p);
      next.push_back(t);
      rest += wt[p];
    }
  for (size_t i = 0; i < c.size(); i++) { // take c[i], having refused c[0..i-1]
    if (w + rest <= best) return;
    grow(next[i], vector<int>(c.begin() + i + 1, c.end()), w + wt[c[i]]);
    rest -= wt[c[i]];
  }
}
static int upper(const char *file, const char *side, const char *tiles) {
  ifstream f(file);
  ll n, F, a, b, m;
  need(bool(f >> n >> F >> a >> b >> m), "bad file");
  if (side) need(sscanf(side, "%lld/%lld", &a, &b) == 2, "bad side");
  if (tiles) n = atoll(tiles);
  map<pt, ll> W;
  ll total = 0, e[3], w;
  while (f >> e[0] >> e[1] >> e[2] >> w) {
    need(e[0] + e[1] + e[2] == F && w > 0, "bad row");
    sort(e, e + 3);
    do {
      need(!W.count({e[0], e[1]}), "point twice");
      W[{e[0], e[1]}] = w;
      total += w;
    } while (next_permutation(e, e + 3));
  }
  need(F % m == 0, "key points off the grid");
  vector<pt> P, key;
  size_t weighted = W.size();
  for (ll i = 0; i <= F; i += F / m)
    for (ll j = 0; i + j <= F; j += F / m) {
      key.push_back({i, j});
      W.insert({{i, j}, 0});
    }
  for (size_t x = 0; x < key.size(); x++)
    for (size_t y = 0; y < x; y++) {
      ll X = 2 * (key[x].first - key[y].first) + key[x].second - key[y].second, Y = key[x].second - key[y].second;
      need((X * X + 3 * Y * Y) * a * a > 4 * F * F * b * b, "two key points at distance 1 or less");
    }
  need(n >= (ll)key.size(), "fewer tiles than key points");
  for (auto &z : W) {
    P.push_back({2 * z.first.first + z.first.second, z.first.second});
    wt.push_back(z.second);
  }
  set<pt> seen;
  for (auto &x : P)
    for (auto &y : P)
      if (x != y) {
        ll X = x.first - y.first, Y = x.second - y.second, N = X * X + 3 * Y * Y;
        if (N * a * a >= 4 * F * F * b * b) continue; // the two points are 1 or more apart
        if (!seen.insert({X, Y}).second) continue;
        Dir d;
        d.cap = -1;
        while ((d.cap + 1) * (d.cap + 1) * a * a < N * F * F * b * b) d.cap++;
        ll U[3] = {X, (-X - 3 * Y) / 2, 0}, V[3] = {Y, (X - Y) / 2, 0};
        U[2] = -X - U[1];
        V[2] = -Y - V[1];
        for (auto &p : P)
          d.g.push_back(
              {V[0] * p.first - U[0] * p.second, V[1] * p.first - U[1] * p.second, V[2] * p.first - U[2] * p.second});
        for (auto &g : d.g) need(g[0] + g[1] + g[2] == 0, "directions do not add to 0");
        D.push_back(d);
      }
  vector<int> pts;
  for (size_t i = 0; i < P.size(); i++)
    if (wt[i]) pts.push_back(i);
  sort(pts.begin(), pts.end(), [](int x, int y) { return wt[x] > wt[y]; });
  vector<Live> none;
  for (size_t d = 0; d < D.size(); d++) none.push_back({(int)d, {-(1LL << 40), -(1LL << 40), -(1LL << 40)}});
  auto with = [&](int k) {
    vector<Live> l;
    for (size_t d = 0; d < D.size(); d++) l.push_back({(int)d, D[d].g[k]});
    vector<int> c;
    for (int p : pts)
      if (p != k) c.push_back(p);
    best = 0;
    grow(l, c, wt[k]);
    return best;
  };
  ll cap = 0;
  string s;
  for (auto &k : key) {
    pt q = {2 * k.first + k.second, k.second};
    int i = find(P.begin(), P.end(), q) - P.begin();
    ll v = with(i);
    cap += v;
    s += (s.empty() ? "" : ", ") + to_string(v);
  }
  ll any = 0;
  for (int p : pts) any = max(any, with(p));
  cap += (n - (ll)key.size()) * any;
  printf("B n=%lld side %lld/%lld F=%lld: %zu weighted points, total %lld, %zu orientations, %lld sets, key maxima "
         "[%s], any tile %lld, %lld tiles hold at most %lld of %lld: %s\n",
         n, a, b, F, weighted, total, D.size(), nodes, s.c_str(), any, n, cap, total,
         cap < total ? "NO COVERING" : "proves nothing");
  return cap < total ? 0 : 1;
}
typedef vector<pt> Poly;
static ll area2(const Poly &p) {
  ll s = 0;
  for (size_t i = 0; i < p.size(); i++) {
    const pt &a = p[i], &b = p[(i + 1) % p.size()];
    s += a.first * b.second - a.second * b.first;
  }
  return s < 0 ? -s : s;
}
static Poly half(const Poly &p, ll u, ll v, ll c) { // part with u*i + v*j <= c
  Poly r;
  for (size_t k = 0; k < p.size(); k++) {
    pt a = p[k], b = p[(k + 1) % p.size()];
    ll fa = u * a.first + v * a.second - c, fb = u * b.first + v * b.second - c;
    if (fa <= 0) r.push_back(a);
    if ((fa < 0 && fb > 0) || (fa > 0 && fb < 0)) {
      ll x = a.first * fb - b.first * fa, y = a.second * fb - b.second * fa, z = fb - fa;
      need(x % z == 0 && y % z == 0, "corner off the grid");
      r.push_back({x / z, y / z});
    }
  }
  return r;
}
static bool covering(const string &line) {
  istringstream in(line);
  string name, z;
  ll n, S, q;
  in >> name >> n >> S >> q;
  vector<Poly> left{{{0, 0}, {S, 0}, {0, S}}};
  ll k = 0;
  while (in >> z) {
    ll x, y;
    char c;
    need(sscanf(z.c_str(), "%lld,%lld%c", &x, &y, &c) == 3 && (c == '+' || c == '-'), "bad tile");
    k++;
    ll e = c == '+' ? 1 : -1, H[3][3] = {{-e, 0, -e * x}, {0, -e, -e * y}, {e, e, e * (x + y) + q}};
    vector<Poly> out;
    for (Poly r : left)
      for (auto &h : H) {
        Poly o = half(r, -h[0], -h[1], -h[2]);
        if (o.size() > 2 && area2(o)) out.push_back(o);
        r = half(r, h[0], h[1], h[2]);
        if (r.size() < 3) break;
      }
    left = out;
  }
  need(k == n, "wrong number of tiles");
  ll s = 0;
  for (auto &r : left) s += area2(r);
  printf("B covering %s: side %lld/%lld, %lld unit tiles, uncovered area %lld of %lld: %s\n", name.c_str(), S, q, n, s,
         S * S, s ? "NOT covered" : "COVERED");
  return s == 0;
}
int main(int c, char **v) {
  need(c > 1, "no file");
  if (string(v[1]) == "covering") {
    ifstream f(c > 2 ? v[2] : "coverings.txt");
    string l;
    bool ok = true;
    int k = 0;
    while (getline(f, l))
      if (!l.empty()) {
        ok = covering(l) && ok;
        k++;
      }
    return ok && k ? 0 : 1;
  }
  return upper(v[1], c > 2 ? v[2] : 0, c > 3 ? v[3] : 0);
}
