// Enumeration used by q7.py.  Returns graded dimensions of
// F7[A,B,C,D]/(F,q, minors(dF,dq)) in degree 11, when at least 16
// (17 if two rational lines are removed).  Ordering AA,AB,...,DD.
// All basis matrices are small.  Eliminate by exact modular arithmetic.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>
using namespace std;
using Mon = array<int, 4>;
using Quad = array<int, 10>;
using Vec = array<int, 4>;
vector<Mon> deg[12];
map<Mon, int> index0;
Mon e[4] = {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}};
int cmp[4][4];
Mon operator+(Mon x, Mon y) {
  for (int i = 0; i < 4; i++)
    x[i] += y[i];
  return x;
}
Mon operator*(Mon x, int y) {
  for (int i = 0; i < 4; i++)
    x[i] *= y;
  return x;
}
Quad operator+(Quad x, Quad y) {
  for (int i = 0; i < 10; i++)
    x[i] += y[i];
  return x;
}
Quad operator*(Quad x, int y) {
  for (int i = 0; i < 10; i++)
    x[i] *= y;
  return x;
}
Quad operator*(Vec x, Vec y) {
  Quad r = {};
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      r[cmp[i][j]] += x[i] * y[j];
  return r;
}
void init() {
  for (int n = 0; n <= 11; n++)
    for (int i = n; i >= 0; i--)
      for (int j = n - i; j >= 0; j--)
        for (int k = n - i - j; k >= 0; k--) {
          Mon x = {i, j, k, n - i - j - k};
          index0[x] = deg[n].size();
          deg[n].push_back(x);
        }
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      cmp[i][j] = index0[e[i] + e[j]];
}
int p, D, limit, inv[256];
unsigned char divi[256][256], minus0[256][256], mult[256][256];
using Row = array<unsigned char, 370>;
int rank0, cols;
Row mat[370];
bool seen[370];
int nz[370][371];
void rankinit(int prime, int degree) {
  p = prime;
  D = degree;
  cols = deg[D].size();
  assert(cols < 370);
  for (int i = 1; i < p; i++)
    for (int j = 1; j < p; j++)
      if ((i * j) % p == 1)
        inv[i] = j;
  for (int i = 0; i < p; i++)
    for (int j = 0; j < p; j++) {
      divi[i][j] = i * inv[j] % p;
      minus0[i][j] = (i + p - j) % p;
      mult[i][j] = i * j % p;
    }
}
bool insert0(Row &r) {
  for (int i = 0; i < cols; i++)
    if (r[i]) {
      if (seen[i]) {
        int k = r[i];
        const unsigned char *f = mult[k];
        for (int l = 1; l <= nz[i][0]; l++) {
          int j = nz[i][l];
          r[j] = minus0[r[j]][f[mat[i][j]]];
        }
      } else {
        seen[i] = true;
        rank0++;
        int n = 0;
        for (int j = i; j < cols; j++)
          if (r[j]) {
            mat[i][j] = divi[r[j]][r[i]];
            nz[i][++n] = j;
          }
        nz[i][0] = n;
        return rank0 > limit;
      }
    }
  return false;
}
struct Pack {
  int k;
  int ix[10], mul[10], id[10];
};
vector<Pack> qrm;
void packinit() {
  qrm.clear();
  for (auto t : deg[D - 2]) {
    Pack u = {};
    u.k = 10;
    for (int i = 0; i < 10; i++) {
      u.ix[i] = index0[t + deg[2][i]];
      u.id[i] = i;
      u.mul[i] = 1;
    }
    qrm.push_back(u);
  }
  for (auto t : deg[D - 5]) {
    Pack u = {};
    u.k = 4;
    for (int i = 0; i < 4; i++) {
      u.ix[i] = index0[t + e[i] * 5];
      u.id[i] = 10;
      u.mul[i] = 1;
    }
    qrm.push_back(u);
  }
  for (auto t : deg[D - 5])
    for (int i = 0; i < 4; i++)
      for (int j = i + 1; j < 4; j++) {
        Pack u = {};
        u.k = 8;
        for (int k = 0; k < 4; k++) {
          u.ix[k] = index0[t + e[i] * 4 + e[k]];
          u.id[k] = cmp[j][k];
          u.mul[k] = 1 + (j == k);
          u.ix[k + 4] = index0[t + e[j] * 4 + e[k]];
          u.id[k + 4] = cmp[i][k];
          u.mul[k + 4] = p - (1 + (i == k));
        }
        qrm.push_back(u);
      }
}
int test(Quad q, int want) {
  limit = cols - want;
  rank0 = 0;
  fill(seen, seen + cols, false);
  int qq[11];
  for (int i = 0; i < 10; i++)
    qq[i] = (q[i] % p + p) % p;
  qq[10] = 1;
  for (const auto &t : qrm) {
    Row r = {};
    for (int i = 0; i < t.k; i++)
      r[t.ix[i]] = mult[t.mul[i]][qq[t.id[i]]];
    if (insert0(r))
      break;
  }
  return cols - rank0;
}
Quad norm(Quad q) {
  for (auto &c : q)
    c = (c % p + p) % p;
  for (int c : q)
    if (c) {
      for (auto &x : q)
        x = x * inv[c] % p;
      break;
    }
  return q;
}
Quad perm(Quad q, Mon s) {
  Quad qp = {};
  for (int i = 0; i < 4; i++)
    for (int j = i; j < 4; j++)
      qp[cmp[i][j]] = q[cmp[s[i]][s[j]]];
  return norm(qp);
}
struct Term {
  int a, b, c;
};
int idx(int i, int j) { return (i + j) * (i + j + 1) / 2 + j; }
int plane(int n, int m, vector<Term> terms) {
  cols = (m + 1) * (m + 2) / 2;
  assert(cols < 370);
  limit = cols + 1;
  rank0 = 0;
  fill(seen, seen + cols, false);
  vector<pair<int, int>> tm[3];
  for (auto t : terms)
    for (int k = 0; k < 3; k++) {
      int a[3] = {t.a, t.b, n - t.a - t.b};
      int c = ((t.c * a[k]) % p + p) % p;
      if (!c)
        continue;
      tm[k].push_back({(t.a - (k == 0)) * 100 + t.b - (k == 1), c});
    }
  for (int w = m - n + 1; w >= 0; w--)
    for (int i = 0; i <= w; i++)
      for (int k = 0; k < 3; k++) {
        Row r = {};
        for (auto [ij, c] : tm[k]) {
          int ix = cols - 1 - idx(i + ij / 100, w - i + ij % 100);
          r[ix] = (r[ix] + c) % p;
        }
        insert0(r);
      }
  return cols - rank0;
}
void star9() {
  using P = array<int, 6>;
  int n = 0;
  int worst[5] = {};
  int exc = 0;
  for (int i = 1; i < 117649; i++) {
    P t = {};
    int j = i;
    for (int k = 0; k < 6; k++) {
      t[k] = j % 7;
      j /= 7;
    }
    auto [a, b, c, d, e, f] = t;
    vector<Term> phi = {{4, 0, 1}, {2, 2, 10}, {0, 4, 5}};
    if (!f) {
      // u*phi or u*(u+1)*phi plus u*(a*u+b*v+c)+d*v+e
      vector<Term> q = {{2, 0, a}, {1, 1, b}, {1, 0, c}, {0, 1, d}, {0, 0, e}};
      if (d) {
        auto s = q;
        for (auto v : phi)
          s.push_back({v.a + 2, v.b, v.c});
        worst[0] = max(worst[0], plane(6, 13, s));
      }
      for (auto v : phi)
        q.push_back({v.a + 1, v.b, v.c});
      if (d || e)
        worst[1] = max(worst[1], plane(5, 10, q));
      for (auto v : phi)
        q.push_back({v.a + 2, v.b, v.c});
      // divisible by u or u+1
      if ((d || e) && (d != b || (a - c + e) % p))
        worst[2] = max(worst[2], plane(6, 13, q));
    }
    // u*phi^2 + (a+b*u+c*v)*phi + d+e*u+f*v
    bool ok = true;
    for (int r = 1; r <= 6; r++)
      for (int v : {1, 6}) {
        int x = r * r * r * r % 7, y = x * r % 7;
        P h = {a * y % 7,     b * x % 7,     c * x * v % 7,
               d * x * y % 7, e * x * x % 7, f * x * x * v % 7};
        if (h < t)
          ok = false;
      }
    if (!ok)
      continue;
    n++;
    bool square = (c == 0 && f == 0 && (b * b - 4 * e) % 7 == 0);
    if ((square && (2 * d - a * b) % 7 == 0) || !(d || e || f)) {
      exc++;
      continue;
    }
    vector<Term> ss = {
        {9, 0, 1}, {7, 2, 20}, {5, 4, 110}, {3, 6, 100}, {1, 8, 25}};
    for (Term q : phi) {
      ss.push_back({q.a, q.b, q.c * a});
      ss.push_back({q.a + 1, q.b, q.c * b});
      ss.push_back({q.a, q.b + 1, q.c * c});
    }
    for (Term q : vector<Term>{{0, 0, d}, {1, 0, e}, {0, 1, f}})
      ss.push_back(q);
    int h = plane(9, 24, ss);
    int idx0 = 3 + square;
    worst[idx0] = max(worst[idx0], h);
  }
  printf("%d %d", n, exc);
  for (int k : worst)
    printf(" %d", k);
  puts("");
}

int main(int argc, char **argv) {
  if (argc != 2 || atoi(argv[1]) < 1 || atoi(argv[1]) > 4)
    return 1;
  init();
  rankinit(7, 11);
  packinit();
  int ty = atoi(argv[1]);
  if (ty == 4) {
    star9();
    return 0;
  }
  int want = ty == 1 ? 17 : 16;
  vector<Quad> B;
  int N = 0, nok = 0;
  Vec U = e[0] + e[1], V = e[0] + e[2], T = U + e[2] + e[3], W = e[2] + e[3];
  if (ty == 1 || ty == 2) {
    Quad q = U * V;
    if (ty == 2)
      for (int i = 0; i < 10; i++)
        q[i] = count(deg[2][i].begin(), deg[2][i].end(), 1) == 2;
    B.push_back(q);
    for (int i = 0; i < 4; i++)
      B.push_back(T * e[i]);
  } else {
    for (int i = 0; i < 4; i++)
      B.push_back(U * e[i]);
    for (int i = 1; i < 4; i++)
      B.push_back(W * e[i]);
  }
  Mon s = {0, 1, 2, 3};
  vector<Mon> ps;
  // Stabilizers of the omitted pair of lines, the conic and one line.
  do {
    if ((ty == 1 && !((s[0] == 3 - s[3]) && (s[1] == 3 - s[2]))) ||
        (ty == 3 && ((s[0] / 2) != (s[1] / 2))))
      continue;
    ps.push_back(s);
  } while (next_permutation(s.begin(), s.end()));
  for (int i = 0; i < int(B.size()); i++) {
    int hi = 1;
    for (int j = i + 1; j < int(B.size()); j++)
      hi *= p;
    for (int x = 0; x < hi; x++) {
      Quad q = B[i];
      int t = x;
      for (int j = i + 1; j < int(B.size()); j++) {
        q = q + B[j] * (t % p);
        t /= p;
      }
      q = norm(q);
      bool good = true;
      for (auto j : ps)
        if (perm(q, j) < q) {
          good = false;
          break;
        }
      if (!good)
        continue;
      N++;
      int h = test(q, want);
      if (h < want)
        continue;
      nok++;
      printf("%d %d", h, i);
      for (int c : q)
        printf(" %d", c);
      puts("");
    }
  }
  fprintf(stderr, "p %d D%d ty%d #ps%zu N%d ok%d\n", p, D, ty, ps.size(), N,
          nok);
}
