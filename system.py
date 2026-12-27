"""system.py -- the constraint system of the anchored three-point relaxation for m1(R^d), in exact rational arithmetic.
Shared by the search (float) and the verifier (exact).  Written with AI Assistant.

Setting.  A measurable set avoiding distance 1 with upper density close to m1(R^d) can be replaced by a periodic compact
set K that avoids every distance in an open interval around 1 (Davies, arXiv:2610.12301, proof of Theorem 8.1).  Let
delta be the density of K, F(x) = density of K and K - x, T(x, y) = density of K, K - x and K - y.  Write
  phi(r)    = (spherical average of F on |x| = r) / delta = delta + int Omega(r t) dmu(t),
  mu        = (Fourier coefficients a_xi of F, xi != 0, placed at t = 2 pi |xi|) / delta,  mu >= 0,  mu(0,inf) = 1 - delta,
  Omega(z)  = Gamma(nu+1) (2/z)^nu J_nu(z)  (nu = d/2 - 1),   jt_l(z) = Gamma(nu+1) 2^nu J_{nu+l}(z) / z^nu  (jt_0 = Omega).
For shells of radii r_i, r_j around an anchor 0 in K, the conditional triple density m_ij(c) = T(x, y)/delta
(|x| = r_i, |y| = r_j, <x,y> = r_i r_j c) is expanded in normalised Gegenbauer polynomials P_l (P_l(1) = 1):
  m_ij(c) = sum_l h_l M_l[i, j] P_l(c),  h_l = dimension of degree-l spherical harmonics in R^d.

Valid constraints (finite variables dl = delta and M_l[i, j], i <= j, l <= L; the measure mu):
  mass   dl + mu(0, inf) = 1                       (the verifier uses mu(0, inf) = 1 - dl and g >= -eta)
  F1     phi(1) = 0
  H_j    int t^j jt_j(t) dmu = 0, j = 1..J, J = floor((d-1)/2)   (radial derivatives of the spherical average of F vanish
         at r = 1, because F vanishes on an annulus around the unit sphere; Davies, Theorem 8.1)
  phi>=0 phi(r) >= 0 on a rational grid of r
  tri    phi(a) + phi(b) - phi(a + b) <= 1 for listed rational a, b > 0   (collinear points 0, a u, (a + b) u with weights
         (1, -1, 1): n = 1_K(x) - 1_K(x + a u) + 1_K(x + (a + b) u) is an integer, so n (n - 1) >= 0; average over x and
         over the direction u.  The case a = b is Crocker's inequality 2 f(a) - f(2a) <= 1 (Zenodo 10.5281/zenodo.23452776);
         general a, b is used in the truth-mines Lean packages (github.com/tomato414941/truth-mines, UnitDistanceDensity7D/10D))
  mode   [[1, phi_i], [phi_j, M_0]] >= 0 and M_l >= 0 (l >= 1)   (T is a positive semidefinite kernel)
  diag   sum_{l <= L} h_l M_l[i, i] <= phi(r_i)       (m_ii(1) = phi(r_i) and the omitted terms l > L are >= 0)
  Bern   for every Bernstein polynomial b_a of degree K <= L on [-1, 1] (b_a >= 0), with s = int m_ij b_a dsigma:
         s >= 0,  s <= phi_i Ib_a,  s <= phi_j Ib_a,  s >= (phi_i + phi_j - 1) Ib_a,  s <= int phi(|x-y|) b_a dsigma
         (pointwise: 0 <= T <= F(x), F(y), F(x-y) and F(x) + F(y) - T <= delta).
  bridge for every l <= L, over the radii and radius 1:  [l=0] dl + int jt_l(a t) jt_l(b t) dmu - M_l[a, b] >= 0
         (the kernel F(x-y) - T(x,y) = density of (complement of K) and K - x and K - y is positive semidefinite;
         T vanishes when |x| = 1).
dsigma is the normalised measure (1-c^2)^(nu-1/2) dc on [-1, 1]; every integral of a polynomial against it is rational.

A linear expression is (terms: {var: Fr}, mu: {basis: Fr}, const: Fr).  Bases for the mu part:
  ('one',) = 1,  ('om', r) = Omega(r t),  ('h', j) = t^j jt_j(t),  ('jj', l, a, b) = jt_l(a t) jt_l(b t), a <= b.
A constraint is (kind, data, name): kind 'eq' (expr = 0), 'le' (expr <= 0), 'psd' (data = (size, {(a, b): expr}),
symmetric, only a <= b stored)."""
from fractions import Fraction as Fr
from math import comb


def Q(x):
    return x if isinstance(x, Fr) else Fr(x)


class Lin:
    __slots__ = ("t", "m", "c")

    def __init__(self, t=None, m=None, c=0):
        self.t = dict(t or {}); self.m = dict(m or {}); self.c = Fr(c)

    def add(self, o, s=1):
        s = Fr(s); r = Lin(self.t, self.m, self.c)
        for k, v in o.t.items():
            r.t[k] = r.t.get(k, 0) + s * v
        for k, v in o.m.items():
            r.m[k] = r.m.get(k, 0) + s * v
        r.c += s * o.c
        return r

    def scale(self, s):
        s = Fr(s); return Lin({k: s * v for k, v in self.t.items()}, {k: s * v for k, v in self.m.items()}, s * self.c)


def poly_mul(p, q):
    r = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                r[i + j] += a * b
    return r


class System:
    def __init__(self, d, R, L, K, rgrid, Jmax=None, tri=None):
        self.tri = [(Q(a), Q(b)) for a, b in (tri or [])]
        self.d = d; self.nu = Fr(d - 2, 2); self.J = (d - 1) // 2 if Jmax is None else min(Jmax, (d - 1) // 2)
        self.R = [Q(r) for r in R]; self.n = len(self.R); self.L = L; self.K = K
        self.rgrid = [Q(r) for r in rgrid]
        assert K <= L
        nu = self.nu
        # moments of dsigma: int c^(2m) dsigma = prod_{i<m} (i+1/2)/(i+nu+1)
        self.mom = [Fr(1)]
        for k in range(1, 2 * L + 2):
            if k % 2: self.mom.append(Fr(0))
            else:
                m = k // 2; self.mom.append(self.mom[k - 2] * (Fr(m - 1) + Fr(1, 2)) / (Fr(m - 1) + nu + 1))
        # Gegenbauer C_l^nu as coefficient lists, normalised P_l = C_l / C_l(1), h_l
        C = [[Fr(1)], [Fr(0), 2 * nu]]
        for l in range(1, L):
            a = [Fr(0)] + [2 * (l + nu) * x for x in C[l]]
            b = C[l - 1] + [Fr(0)] * (len(a) - len(C[l - 1]))
            C.append([(a[i] - (l + 2 * nu - 1) * b[i]) / (l + 1) for i in range(len(a))])
        self.P = []; self.h = []
        for l in range(L + 1):
            c1 = sum(C[l]); self.P.append([x / c1 for x in C[l]])
            self.h.append(Fr(1) if l == 0 else (nu + l) / nu * c1)
        # Bernstein polynomials on [-1,1] and e[a][l] = int P_l b_a dsigma
        half = Fr(1, 2)
        self.e = []
        for a in range(K + 1):
            p = [Fr(comb(K, a))]
            for _ in range(a): p = poly_mul(p, [half, half])
            for _ in range(K - a): p = poly_mul(p, [half, -half])
            row = []
            for l in range(L + 1):
                q = poly_mul(p, self.P[l]); row.append(sum(x * self.mom[i] for i, x in enumerate(q)))
            self.e.append(row)
        self.ib = [self.e[a][0] for a in range(K + 1)]

    def M(self, l, i, j):
        return ('M', l, min(i, j), max(i, j))

    def phi(self, r):
        return Lin({('dl',): 1}, {('om', Q(r)): 1}, 0)

    def jjkey(self, l, a, b):
        a, b = Q(a), Q(b)
        return ('jj', l, min(a, b), max(a, b))

    def build(self):
        R, n, L, K = self.R, self.n, self.L, self.K
        C = []
        C.append(('eq', Lin({('dl',): 1}, {('one',): 1}, -1), ('mass',)))
        C.append(('eq', self.phi(1), ('F1',)))
        for j in range(1, self.J + 1):
            C.append(('eq', Lin({}, {('h', j): 1}, 0), ('H', j)))
        for k, r in enumerate(self.rgrid):
            C.append(('le', self.phi(r).scale(-1), ('phi>=0', k)))
        # collinear three-point (hypermetric) inequalities: phi(a) + phi(b) - phi(a + b) <= 1
        for k, (a, b) in enumerate(self.tri):
            C.append(('le', self.phi(a).add(self.phi(b)).add(self.phi(a + b), -1).add(Lin({}, {}, -1)), ('tri', k)))
        ph = [self.phi(r) for r in R]
        # modes
        for l in range(L + 1):
            ent = {}
            if l == 0:
                ent[(0, 0)] = Lin({}, {}, 1)
                for i in range(n):
                    ent[(0, i + 1)] = ph[i]
                    for j in range(i, n): ent[(i + 1, j + 1)] = Lin({self.M(0, i, j): 1})
                C.append(('psd', (n + 1, ent), ('mode', 0)))
            else:
                for i in range(n):
                    for j in range(i, n): ent[(i, j)] = Lin({self.M(l, i, j): 1})
                C.append(('psd', (n, ent), ('mode', l)))
        # diag
        for i in range(n):
            t = {self.M(l, i, i): self.h[l] for l in range(L + 1)}
            C.append(('le', Lin(t).add(ph[i], -1), ('diag', i)))
        # Bernstein-tested Boolean inequalities
        for i in range(n):
            for j in range(i, n):
                for a in range(K + 1):
                    s = Lin({self.M(l, i, j): self.h[l] * self.e[a][l] for l in range(K + 1) if self.e[a][l] != 0})
                    ib = self.ib[a]
                    C.append(('le', s.scale(-1), ('B0', i, j, a)))
                    C.append(('le', s.add(ph[i], -ib), ('Bi', i, j, a)))
                    if j != i: C.append(('le', s.add(ph[j], -ib), ('Bj', i, j, a)))
                    C.append(('le', ph[i].add(ph[j]).add(Lin({}, {}, -1)).scale(ib).add(s, -1), ('BV', i, j, a)))
                    U = Lin({('dl',): ib}, {self.jjkey(l, R[i], R[j]): self.h[l] * self.e[a][l] for l in range(K + 1) if self.e[a][l] != 0})
                    C.append(('le', s.add(U, -1), ('BU', i, j, a)))
        # bridges
        ext = R + [Fr(1)]
        for l in range(L + 1):
            ent = {}
            for a in range(n + 1):
                for b in range(a, n + 1):
                    x = Lin({} if l else {('dl',): 1}, {self.jjkey(l, ext[a], ext[b]): 1}, 0)
                    if b < n: x = x.add(Lin({self.M(l, a, b): 1}), -1)
                    ent[(a, b)] = x
            C.append(('psd', (n + 1, ent), ('bridge', l)))
        self.cons = C
        return C


def from_cfg(cfg):
    return System(cfg["d"], [Fr(x) for x in cfg["R"]], cfg["L"], cfg["K"], [Fr(x) for x in cfg["rgrid"]], cfg.get("Jmax"),
                  [(Fr(a), Fr(b)) for a, b in cfg.get("tri", [])])


def mvar_bound(sysm, v):
    """|M_l[i,j]| <= 1/h_l for every feasible point (diag: h_l M_l[ii] <= phi_i <= 1 with M_l[ii] >= 0; PSD)."""
    return 1 / sysm.h[v[1]]
