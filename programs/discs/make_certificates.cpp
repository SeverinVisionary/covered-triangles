// make_certificates.cpp   usage: make_certificates n r0 typesfile certfile openfile threads [from to [step]]
// Finds certificates of Lemma 9, one per type. Floating point search: nothing here is trusted, the checkers judge.
// Each type: least R with |w_f - c_i|^2 <= R for all rods, by a logarithmic barrier. At each centre of the barrier the
// forces m(w_f - c_i) are nearly balanced and give a lower bound for r. Rounding to integers: the balance is repaired
// along a spanning tree of the graph of discs and faces. The smallest scale that still proves > r0 is used.
// certfile: line number of the type (from 0), then the integer forces (basis e1, e2) for all rods, rods in the order of
// the word. openfile: line number, value (upper), bound (lower) of the types that were not closed.
#include <bits/stdc++.h>
#include <thread>
using namespace std;
typedef long long ll;
typedef __int128 LL;
static const double S3 = sqrt(3) / 2;
static int n;
struct Type {
  vector<array<int, 3>> F;
  vector<array<int, 2>> rod;
}; // rods: face, disc
static Type decode(const string &w) {
  Type t;
  int cnt[20][20] = {};
  auto put = [&](int x, int y) {
    cnt[x][y]++;
    cnt[y][x]++;
  };
  put(0, 1);
  put(0, 2);
  put(1, 2);
  vector<array<int, 2>> q = {{0, 1}, {0, 2}, {1, 2}};
  size_t k = 0;
  for (size_t i = 0; i < q.size(); i++) {
    int x = q[i][0], y = q[i][1];
    if (cnt[x][y] == 2) continue;
    int z = w[k++] - 'a';
    t.F.push_back({x, y, z});
    put(x, y);
    put(x, z);
    put(y, z);
    q.push_back({x, z});
    q.push_back({y, z});
  }
  for (int f = 0; f < (int)t.F.size(); f++)
    for (int x : t.F[f])
      if (x > 2) t.rod.push_back({f, x - 3});
  return t;
}
struct Pt {
  double bx, by;
  int d;
  double e[2][2];
  int kind;
}; // point = base + free directions; kind: bit mask of its sides
static Pt point(const array<int, 3> &f) {
  int m = 0;
  for (int x : f)
    if (x < 3) m |= 1 << x;
  switch (m) {
  case 3:
    return {0, 0, 0, {}, m};
  case 5:
    return {1, 0, 0, {}, m};
  case 6:
    return {.5, S3, 0, {}, m};
  case 1:
    return {0, 0, 1, {{1, 0}}, m};
  case 2:
    return {0, 0, 1, {{.5, S3}}, m};
  case 4:
    return {1, 0, 1, {{-.5, S3}}, m};
  }
  return {0, 0, 2, {{1, 0}, {0, 1}}, 0};
}
static ll isq(LL s) {
  ll h = (ll)sqrtl((long double)s);
  while ((LL)h * h > s) h--;
  while ((LL)(h + 1) * (h + 1) <= s) h++;
  return (LL)h * h < s ? h + 1 : h;
} // rounded up
static bool rounding(const Type &t, const vector<Pt> &W, const vector<array<double, 2>> &Y, double scale, double r0,
                     vector<ll> &y) {
  int m = t.rod.size(), nf = t.F.size(), V = nf + n;
  y.resize(2 * m);
  for (int k = 0; k < m; k++) {
    double b = Y[k][1] / S3, a = Y[k][0] - b / 2;
    y[2 * k] = llround(a * scale);
    y[2 * k + 1] = llround(b * scale);
  }
  vector<int> par(V, -1), ord;
  vector<vector<int>> at(V);
  for (int k = 0; k < m; k++) {
    at[t.rod[k][0]].push_back(k);
    at[nf + t.rod[k][1]].push_back(k);
  }
  vector<char> seen(V, 0);
  for (int f = 0; f < nf; f++)
    if (W[f].d == 0) {
      seen[f] = 1;
      ord.push_back(f);
    }
  for (size_t i = 0; i < ord.size(); i++)
    for (int k : at[ord[i]]) {
      int a = t.rod[k][0], b = nf + t.rod[k][1], o = ord[i] == a ? b : a;
      if (!seen[o]) {
        seen[o] = 1;
        par[o] = k;
        ord.push_back(o);
      }
    }
  for (int i = V - 1; i >= 0; i--) {
    int u = ord[i];
    if (par[u] < 0) continue;
    ll a = 0, b = 0;
    for (int k : at[u]) {
      a += y[2 * k];
      b += y[2 * k + 1];
    }
    if (u < nf) {
      if (W[u].kind == 1) {
        ll q = llround(-b / 2.);
        a -= q;
        b += 2 * q;
      } else if (W[u].kind == 2) {
        ll q = llround(-a / 2.);
        b -= q;
        a += 2 * q;
      } else if (W[u].kind == 4) {
        ll q = llround((a + b) / 2.);
        a -= q;
        b -= q;
      }
    }
    y[2 * par[u]] -= a;
    y[2 * par[u] + 1] -= b;
  }
  LL den = 0;
  ll num = 0;
  for (int k = 0; k < m; k++) {
    LL a = y[2 * k], b = y[2 * k + 1];
    den += isq(a * a + a * b + b * b);
    int d = W[t.rod[k][0]].kind;
    if (d == 4 || d == 5)
      num += 2 * a + b;
    else if (d == 6)
      num += a + 2 * b;
  }
  return (long double)num > 2 * (long double)r0 * (long double)den * (1 + 1e-15L);
}
// returns true if closed
static bool solve(const Type &t, double r0, vector<ll> &y, double &lo, double &hi) {
  int m = t.rod.size(), nf = t.F.size(), D = 2 * n + 1;
  vector<Pt> W;
  for (auto &f : t.F) W.push_back(point(f));
  vector<array<double, 2>> w(nf), Y(m), v(m);
  vector<array<double, 2>> pr(nf, {0, 0});
  vector<double> c(2 * n);
  for (int i = 0; i < n; i++) {
    c[2 * i] = .5;
    c[2 * i + 1] = S3 / 3;
  }
  for (int f = 0; f < nf; f++)
    if (W[f].kind == 0)
      pr[f] = {.5, S3 / 3};
    else if (W[f].d == 1)
      pr[f] = {.5, 0};
  double R = 2, s = 30;
  lo = 0;
  hi = 9;
  auto rods = [&](const vector<double> &c, const vector<array<double, 2>> &pr) {
    for (int f = 0; f < nf; f++) {
      w[f] = {W[f].bx, W[f].by};
      for (int j = 0; j < W[f].d; j++)
        for (int q = 0; q < 2; q++) w[f][q] += pr[f][j] * W[f].e[j][q];
    }
    for (int k = 0; k < m; k++) {
      int f = t.rod[k][0], i = t.rod[k][1];
      v[k] = {w[f][0] - c[2 * i], w[f][1] - c[2 * i + 1]};
    }
  };
  auto val = [&](double R) {
    double q = s * R;
    for (int k = 0; k < m; k++) {
      double g = R - v[k][0] * v[k][0] - v[k][1] * v[k][1];
      if (g <= 0) return 1e300;
      q -= log(g);
    }
    return q;
  };
  vector<double> H(D * D), G(D), dx(D);
  rods(c, pr);
  for (; s < 1e13; s *= 6) {
    for (int it = 0; it < 50; it++) {
      fill(H.begin(), H.end(), 0);
      fill(G.begin(), G.end(), 0);
      G[D - 1] = s;
      struct Q {
        double A[2][2], g[2], B[3][2][2], bR[2];
        int i[3], c;
      };
      vector<Q> E(nf);
      for (auto &e : E) memset(&e, 0, sizeof e);
      for (int k = 0; k < m; k++) {
        int f = t.rod[k][0], i = t.rod[k][1];
        double x = v[k][0], z = v[k][1], g = 1 / (R - x * x - z * z),
               K[2][2] = {{4 * g * g * x * x + 2 * g, 4 * g * g * x * z},
                          {4 * g * g * x * z, 4 * g * g * z * z + 2 * g}},
               L[2] = {-2 * g * g * x, -2 * g * g * z}; // Hessian in v, and mixed with R
        G[2 * i] -= 2 * g * x;
        G[2 * i + 1] -= 2 * g * z;
        G[D - 1] -= g;
        for (int a = 0; a < 2; a++) {
          for (int b = 0; b < 2; b++) H[(2 * i + a) * D + 2 * i + b] += K[a][b];
          H[(2 * i + a) * D + D - 1] -= L[a];
          H[(D - 1) * D + 2 * i + a] -= L[a];
        }
        H[D * D - 1] += g * g;
        Q &e = E[f];
        int q = e.c++;
        e.i[q] = i;
        for (int a = 0; a < W[f].d; a++) {
          const double *u = W[f].e[a];
          e.g[a] += 2 * g * (x * u[0] + z * u[1]);
          e.bR[a] += L[0] * u[0] + L[1] * u[1];
          for (int b = 0; b < W[f].d; b++) {
            const double *o = W[f].e[b];
            e.A[a][b] += u[0] * (K[0][0] * o[0] + K[0][1] * o[1]) + u[1] * (K[1][0] * o[0] + K[1][1] * o[1]);
          }
          for (int b = 0; b < 2; b++) e.B[q][a][b] = -(u[0] * K[0][b] + u[1] * K[1][b]);
        }
      }
      for (int f = 0; f < nf; f++) {
        Q &e = E[f];
        int d = W[f].d;
        if (!d) continue;
        double I[2][2] = {{0}};
        if (d == 1)
          I[0][0] = 1 / e.A[0][0];
        else {
          double q = e.A[0][0] * e.A[1][1] - e.A[0][1] * e.A[1][0];
          I[0][0] = e.A[1][1] / q;
          I[1][1] = e.A[0][0] / q;
          I[0][1] = I[1][0] = -e.A[0][1] / q;
        }
        memcpy(e.A, I, sizeof I);
        int ix[7], K = 0;
        double C[2][7];
        for (int q = 0; q < e.c; q++)
          for (int b = 0; b < 2; b++) {
            ix[K] = 2 * e.i[q] + b;
            for (int a = 0; a < d; a++) C[a][K] = e.B[q][a][b];
            K++;
          }
        ix[K] = D - 1;
        for (int a = 0; a < d; a++) C[a][K] = e.bR[a];
        K++;
        for (int p = 0; p < K; p++) {
          double u[2] = {0, 0};
          for (int a = 0; a < d; a++)
            for (int b = 0; b < d; b++) u[a] += C[b][p] * I[b][a];
          for (int q = 0; q < K; q++)
            for (int a = 0; a < d; a++) H[ix[p] * D + ix[q]] -= u[a] * C[a][q];
          for (int a = 0; a < d; a++) G[ix[p]] -= u[a] * e.g[a];
        }
      }
      for (int j = 0; j < D; j++) {
        double q = H[j * D + j];
        for (int k = 0; k < j; k++) q -= H[j * D + k] * H[j * D + k];
        if (!(q > 0)) return false;
        q = sqrt(q);
        H[j * D + j] = q;
        for (int i = j + 1; i < D; i++) {
          double r = H[i * D + j];
          for (int k = 0; k < j; k++) r -= H[i * D + k] * H[j * D + k];
          H[i * D + j] = r / q;
        }
      }
      for (int i = 0; i < D; i++) {
        double r = -G[i];
        for (int k = 0; k < i; k++) r -= H[i * D + k] * dx[k];
        dx[i] = r / H[i * D + i];
      }
      double dec = 0;
      for (int i = 0; i < D; i++) dec += dx[i] * dx[i];
      for (int i = D - 1; i >= 0; i--) {
        double r = dx[i];
        for (int k = i + 1; k < D; k++) r -= H[k * D + i] * dx[k];
        dx[i] = r / H[i * D + i];
      }
      vector<array<double, 2>> dp(nf, {0, 0});
      for (int f = 0; f < nf; f++) {
        Q &e = E[f];
        int d = W[f].d;
        double g[2] = {-e.g[0], -e.g[1]};
        for (int a = 0; a < d; a++) {
          g[a] -= e.bR[a] * dx[D - 1];
          for (int q = 0; q < e.c; q++)
            for (int b = 0; b < 2; b++) g[a] -= e.B[q][a][b] * dx[2 * e.i[q] + b];
        }
        for (int a = 0; a < d; a++)
          for (int b = 0; b < d; b++) dp[f][a] += e.A[a][b] * g[b];
        for (int a = 0; a < d; a++) dec += e.g[a] * 0;
      }
      double f0 = val(R), a = 1;
      auto c0 = c;
      auto p0 = pr;
      double R0 = R;
      for (; a > 1e-10; a /= 2) {
        for (int i = 0; i < 2 * n; i++) c[i] = c0[i] + a * dx[i];
        for (int f = 0; f < nf; f++)
          for (int q = 0; q < W[f].d; q++) pr[f][q] = p0[f][q] + a * dp[f][q];
        R = R0 + a * dx[D - 1];
        rods(c, pr);
        double f1 = val(R);
        if (f1 <= f0 + 1e-12 * fabs(f0) && f1 < 1e299) break;
      }
      if (a <= 1e-10) {
        c = c0;
        pr = p0;
        R = R0;
        rods(c, pr);
        break;
      }
      if (dec < 1e-8 && a == 1) break;
    }
    double mx = 0, nu = 0, de = 0;
    for (int k = 0; k < m; k++) {
      double q = v[k][0] * v[k][0] + v[k][1] * v[k][1], g = 1 / (R - q) / s;
      mx = max(mx, q);
      Y[k] = {g * v[k][0], g * v[k][1]};
      de += g * sqrt(q);
      int d = W[t.rod[k][0]].kind;
      double X = Y[k][0], Z = Y[k][1];
      if (d == 4 || d == 5)
        nu += X;
      else if (d == 6)
        nu += .5 * X + S3 * Z;
    }
    lo = nu / de;
    hi = sqrt(mx);
    if (lo > r0 * (1 + 3e-9)) {
      double gap = lo / r0 - 1, z = de / m;
      for (double q = 0.3 / gap;; q *= 4) {
        if (q < 20) q = 20;
        if (rounding(t, W, Y, q / z, r0, y)) return true;
        if (q > 1e14) break;
      }
    }
    if (hi < r0 * (1 - 1e-7)) return false;
  }
  return false;
}
int main(int c, char **v) {
  if (c < 7) return 1;
  n = atoi(v[1]);
  double r0 = atof(v[2]);
  ifstream f(v[3]);
  vector<string> T;
  string s;
  while (getline(f, s)) T.push_back(s.substr(0, s.find(' ')));
  size_t a = c > 8 ? atol(v[7]) : 0, b = c > 8 ? min(T.size(), (size_t)atol(v[8])) : T.size(),
         st = c > 9 ? atol(v[9]) : 1;
  int th = atoi(v[6]);
  FILE *o = fopen(v[4], "w"), *u = fopen(v[5], "w");
  size_t block = 4000 * st;
  long closed = 0, left = 0;
  double least = 9;
  for (size_t B = a; B < b; B += block) {
    size_t e = min(b, B + block);
    vector<string> out((e - B + st - 1) / st);
    atomic<size_t> nx(0);
    vector<thread> t;
    mutex mu;
    map<size_t, array<double, 2>> sv;
    for (int q = 0; q < th; q++)
      t.emplace_back([&] {
        for (size_t i; (i = nx++) < out.size();) {
          size_t k = B + i * st;
          Type ty = decode(T[k]);
          vector<ll> y;
          double lo, hi;
          if (solve(ty, r0, y, lo, hi)) {
            string z = to_string(k);
            for (ll x : y) {
              z += ' ';
              if (x)
                z += to_string(x);
              else
                z += '0';
            }
            out[i] = z + "\n";
            lock_guard<mutex> l(mu);
            least = min(least, lo);
          } else {
            lock_guard<mutex> l(mu);
            sv[k] = {hi, lo};
          }
        }
      });
    for (auto &x : t) x.join();
    for (auto &z : out) {
      if (!z.empty()) closed++;
      fputs(z.c_str(), o);
    }
    for (auto &z : sv) {
      fprintf(u, "%zu %.12f %.12f\n", z.first, z.second[0], z.second[1]);
      left++;
    }
  }
  fclose(o);
  fclose(u);
  printf("make_certificates n %d r0 %s types %zu to %zu step %zu: closed %ld (least bound at early stop %.9f, not a "
         "value) left %ld\n",
         n, v[2], a, b, st, closed, least, left);
}
