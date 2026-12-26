// lists_a.cpp   usage: lists_a n p q threads outfile
// First program for the list of types for n discs: all types that Lemma 10 of the complete proof does not exclude at r0 = p/q.
//
// It meets all simple triangulations of the sphere with n + 3 vertices and a named face ABC, and counts them; the count
// must be Tutte's number 2(4n+1)! / ((n+1)! (3n+2)!) (Lemma 11).
// Method: the face ABC leaves a hole with n unused vertices. A hole is an oriented cycle x0 x1 ... together with the
// number of vertices still to be put inside. Its edge x0x1 lies in one more face. The third vertex of that face is a
// new vertex, or a vertex xj of the hole; then the hole is split into two, and the unused vertices are distributed in
// every way. An edge that exists already is not added. New vertices are numbered when they appear and the holes are
// treated in a fixed order, so each named triangulation appears exactly once.
//
// Output, sorted: "word orbit", one line per class under the six ways to name the sides. The word (section 2.3 of the
// complete proof) is the least of the six, orbit is the number of different ones.
#include <bits/stdc++.h>
#include <thread>
using namespace std;
struct Hole {
  signed char k, in;
  signed char x[20];
};
static int n, N;
static long long P, Q;
static string word(const int th[20][20][2], int a, int b,
                   int c) { // walk over the faces from ABC; th[x][y] = the two third vertices of the edge xy
  int lab[20], cnt[20][20];
  memset(lab, -1, sizeof lab);
  memset(cnt, 0, sizeof cnt);
  lab[a] = 0;
  lab[b] = 1;
  lab[c] = 2;
  int L = 3;
  vector<array<int, 3>> q = {{a, b, c}, {a, c, b}, {b, c, a}}; // edge, third vertex of the face it comes from
  auto put = [&](int x, int y) {
    cnt[x][y]++;
    cnt[y][x]++;
  };
  put(a, b);
  put(a, c);
  put(b, c);
  string s;
  for (size_t i = 0; i < q.size(); i++) {
    int x = q[i][0], y = q[i][1];
    if (cnt[x][y] == 2) continue;
    int z = th[x][y][0] == q[i][2] ? th[x][y][1] : th[x][y][0];
    if (lab[z] < 0) lab[z] = L++;
    s += char('a' + lab[z]);
    put(x, y);
    put(x, z);
    put(y, z);
    q.push_back({x, z, y});
    q.push_back({y, z, x});
  }
  return s;
}
struct Walk {
  unsigned adj[20];
  signed char face[40][3];
  int nf = 0, used = 3;
  vector<Hole> st;
  long long total = 0, kept = 0, sum = 0;
  vector<string> out;
  long long node = 0;
  int part, parts;
  bool far() { // true if a rod path is too short for r0 (then the type is excluded)
    for (int Z = 0; Z < 3; Z++) {
      int X = (Z + 1) % 3, Y = (Z + 2) % 3;
      unsigned at[20] = {0};
      int s = -1;
      unsigned fm[40];
      for (int f = 0; f < nf; f++) {
        fm[f] = 1u << face[f][0] | 1u << face[f][1] | 1u << face[f][2];
        for (int j = 0; j < 3; j++) at[face[f][j]] |= 1u << f;
        if ((fm[f] >> X & 1) && (fm[f] >> Y & 1)) s = f;
      }
      unsigned seenF = 1u << s, front = 1u << s, seenD = 7;
      int L = 0;
      while (front) {
        unsigned d = 0;
        for (unsigned t = front; t; t &= t - 1) d |= fm[__builtin_ctz(t)];
        d &= ~seenD;
        seenD |= d;
        unsigned g = 0;
        for (; d; d &= d - 1) g |= at[__builtin_ctz(d)];
        front = g & ~seenF;
        seenF |= front;
        L += 2;
        if (front & at[Z]) {
          if (4LL * L * L * P * P < 3LL * Q * Q) return true;
          if ((front & at[Z] & (at[X] | at[Y])) && L * P < Q) return true;
        }
      }
    }
    return false;
  }
  void leaf() {
    total++;
    if (far()) return;
    kept++;
    int th[20][20][2];
    memset(th, -1, sizeof th);
    auto add = [&](int x, int y, int z) {
      for (int t = 0; t < 2; t++) {
        int *u = t ? th[y][x] : th[x][y];
        (u[0] < 0 ? u[0] : u[1]) = z;
      }
    };
    add(0, 1, 2);
    add(0, 2, 1);
    add(1, 2, 0);
    for (int f = 0; f < nf; f++) {
      int x = face[f][0], y = face[f][1], z = face[f][2];
      add(x, y, z);
      add(x, z, y);
      add(y, z, x);
    }
    string w = word(th, 0, 1, 2);
    static const int S[5][3] = {{1, 2, 0}, {2, 0, 1}, {1, 0, 2}, {0, 2, 1}, {2, 1, 0}};
    set<string> o{w};
    for (auto &p : S) o.insert(word(th, p[0], p[1], p[2]));
    if (*o.begin() == w) {
      out.push_back(w + " " + to_string(o.size()));
      sum += o.size();
    }
  }
  void go() {
    if (st.empty()) {
      leaf();
      return;
    }
    if (nf == 7 && (node++ % parts) != part) return; // share the work: subtrees at depth 7
    Hole h = st.back();
    st.pop_back();
    int a = h.x[0], b = h.x[1];
    if (h.k == 3 && h.in == 0) {
      face[nf][0] = a;
      face[nf][1] = b;
      face[nf][2] = h.x[2];
      nf++;
      go();
      nf--;
      st.push_back(h);
      return;
    }
    if (h.in > 0) {
      int z = used++;
      adj[z] = 1u << a | 1u << b;
      adj[a] |= 1u << z;
      adj[b] |= 1u << z;
      face[nf][0] = a;
      face[nf][1] = b;
      face[nf][2] = z;
      nf++;
      Hole g;
      g.k = h.k + 1;
      g.in = h.in - 1;
      g.x[0] = a;
      g.x[1] = z;
      for (int i = 1; i < h.k; i++) g.x[i + 1] = h.x[i];
      st.push_back(g);
      go();
      st.pop_back();
      nf--;
      adj[a] &= ~(1u << z);
      adj[b] &= ~(1u << z);
      used--;
    }
    for (int j = 2; j < h.k; j++) {
      int z = h.x[j];
      bool nb = j != 2, na = j != h.k - 1; // edges b-z and a-z: new unless they are edges of the hole
      if ((nb && (adj[b] >> z & 1)) || (na && (adj[a] >> z & 1))) continue;
      if (nb) {
        adj[b] |= 1u << z;
        adj[z] |= 1u << b;
      }
      if (na) {
        adj[a] |= 1u << z;
        adj[z] |= 1u << a;
      }
      face[nf][0] = a;
      face[nf][1] = b;
      face[nf][2] = z;
      nf++;
      Hole l, r;
      l.k = 0;
      r.k = 0;
      if (nb)
        for (int i = 1; i <= j; i++) l.x[(int)l.k++] = h.x[i];
      if (na) {
        r.x[(int)r.k++] = a;
        for (int i = j; i < h.k; i++) r.x[(int)r.k++] = h.x[i];
      }
      for (int q = 0; q <= h.in; q++) {
        if ((!nb && q) || (!na && q != h.in)) continue;
        size_t s = st.size();
        if (na) {
          r.in = h.in - q;
          st.push_back(r);
        }
        if (nb) {
          l.in = q;
          st.push_back(l);
        }
        if (nb || na)
          go();
        else if (h.in == 0)
          go();
        st.resize(s);
      }
      nf--;
      if (nb) {
        adj[b] &= ~(1u << z);
        adj[z] &= ~(1u << b);
      }
      if (na) {
        adj[a] &= ~(1u << z);
        adj[z] &= ~(1u << a);
      }
    }
    st.push_back(h);
  }
};
int main(int c, char **v) {
  n = atoi(v[1]);
  P = atoll(v[2]);
  Q = atoll(v[3]);
  N = n + 3;
  if (c != 6 || N > 17 || P > 1000000000 || Q > 1000000000) return 1;
  const int T = atoi(v[4]), S = n < 4 ? 1 : 256;
  atomic<int> nx(0);
  mutex mu;
  long long total = 0, kept = 0, sum = 0;
  vector<thread> th;
  vector<string> all;
  for (int t = 0; t < T; t++)
    th.emplace_back([&] {
      for (int p; (p = nx++) < S;) {
        Walk w;
        w.part = p;
        w.parts = S;
        for (int i = 0; i < 20; i++) w.adj[i] = 0;
        w.adj[0] = 6;
        w.adj[1] = 5;
        w.adj[2] = 3;
        Hole h;
        h.k = 3;
        h.in = n;
        h.x[0] = 0;
        h.x[1] = 1;
        h.x[2] = 2;
        w.st.push_back(h);
        w.go();
        lock_guard<mutex> l(mu);
        total += w.total;
        kept += w.kept;
        sum += w.sum;
        all.insert(all.end(), w.out.begin(), w.out.end());
      }
    });
  for (auto &x : th) x.join();
  sort(all.begin(), all.end());
  ofstream o(v[5]);
  for (auto &s : all) o << s << "\n";
  o.close();
  __int128 tu = 2; // Tutte: 2(4n+1)!/((n+1)!(3n+2)!)
  {
    vector<int> e(80, 0);
    auto fac = [&](int m, int s) {
      for (int i = 2; i <= m; i++) {
        int k = i;
        for (int p = 2; p <= k; p++)
          while (k % p == 0) {
            e[p] += s;
            k /= p;
          }
      }
    };
    fac(4 * n + 1, 1);
    fac(n + 1, -1);
    fac(3 * n + 2, -1);
    e[2]++;
    tu = 1;
    for (int p = 2; p < 80; p++)
      for (int i = 0; i < e[p]; i++) tu *= p;
  }
  bool ok = (long long)tu == total && sum == kept;
  printf("lists_a n %d r0 %lld/%lld rooted %lld Tutte %lld kept %lld classes %zu sum of orbits %lld %s\n", n, P, Q,
         total, (long long)tu, kept, all.size(), sum, ok ? "OK" : "FAILED");
  return !ok;
}
