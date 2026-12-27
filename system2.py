"""system2.py -- system.py (with its collinear family 'tri') plus sum-of-squares (moment matrix) forms of the pointwise Boolean inequalities.
Written with AI Assistant.

For a pair of radii (r_i, r_j) the conditional triple density m = m_ij(c) and the functions
  0 <= m,   m <= phi_i,   m <= phi_j,   m >= phi_i + phi_j - 1,   m <= phi(|x - y|)       (|x - y|^2 = r_i^2 + r_j^2 - 2 r_i r_j c)
hold pointwise on [-1, 1] (system.py, constraint family Bern).  If w(c) >= 0 on [-1, 1] then for every polynomial
basis q_0..q_n the moment matrices
  H0[a, b] = int w q_a q_b dsigma            (a, b <= D/2)
  H1[a, b] = int w (1 - c^2) q_a q_b dsigma   (a, b <= D/2 - 1)
are positive semidefinite (they are Gram matrices of q_a sqrt(w) and q_a sqrt(w (1 - c^2)) in L^2(dsigma)).
We take q_a = s_a P_a (normalised Gegenbauer polynomials, rational scale s_a ~ sqrt(h_a)).  Each entry is linear in the
variables: with G_w(l, a, b) = int w0 P_l P_a P_b dsigma (w0 = 1 or 1 - c^2), and l <= a + b + 2 <= D <= L,
  int m w0 P_a P_b dsigma            = sum_l h_l G_w(l, a, b) M_l[i, j]
  int phi(|x - y|) w0 P_a P_b dsigma = dl I_w(a, b) + sum_l h_l G_w(l, a, b) int jt_l(r_i t) jt_l(r_j t) dmu
(addition theorem for Omega, as in system.py), I_w(a, b) = G_w(0, a, b).  Only modes l <= a + b + 2 enter, so the
truncation at L is exact.  The dual of these constraints is the Lukacs representation p = sigma_0 + (1 - c^2) sigma_1
of a nonnegative polynomial, i.e. the pointwise inequalities tested against every nonnegative polynomial of degree D.
"""
from fractions import Fraction as Fr
from math import isqrt
import system as SY
from system import Lin, poly_mul, Q


class System2(SY.System):
    def __init__(self, d, R, L, K, rgrid, Jmax=None, sos=None, tri=False, col=None):
        super().__init__(d, R, L, K, rgrid, Jmax, col)   # col: collinear list (a, b) -> system.py family 'tri'
        self.sos = sos or {}; self.trig = tri
        D = self.sos.get("D", 0)
        assert D % 2 == 0 and D <= L
        self.D = D
        if not D: return
        h = D // 2
        # moments up to degree 2L + 2 (system.py has up to 2L + 1)
        nu = self.nu
        while len(self.mom) < 2 * L + 4:
            k = len(self.mom)
            if k % 2: self.mom.append(Fr(0))
            else:
                m = k // 2; self.mom.append(self.mom[k - 2] * (Fr(m - 1) + Fr(1, 2)) / (Fr(m - 1) + nu + 1))
        # Pmom[l][k] = int P_l c^k dsigma
        self.Pmom = [[sum(x * self.mom[i + k] for i, x in enumerate(self.P[l])) for k in range(D + 3)] for l in range(L + 1)]
        self.G = {}
        for w in (0, 1):
            n = h + 1 if w == 0 else h
            for a in range(n):
                for b in range(a, n):
                    q = poly_mul(self.P[a], self.P[b])
                    if w == 1: q = poly_mul(q, [Fr(1), Fr(0), Fr(-1)])
                    for l in range(min(L, len(q) - 1) + 1):
                        if (l + a + b) % 2: continue
                        v = sum(x * self.Pmom[l][k] for k, x in enumerate(q) if x)
                        if v: self.G[(w, l, a, b)] = v
        # rational scale s_a ~ sqrt(h_a)
        self.s = [Fr(isqrt(int(self.h[a] * 4 ** 20)), 2 ** 20) if a else Fr(1) for a in range(h + 1)]

    def sos_cons(self, i, j, typ, w):
        R = self.R; h = self.D // 2; n = h + 1 if w == 0 else h
        ph = [self.phi(r) for r in R]
        ent = {}
        for a in range(n):
            for b in range(a, n):
                mt = {}; jt = {}
                for l in range(min(self.L, a + b + 2 * w) + 1):
                    g = self.G.get((w, l, a, b))
                    if g:
                        mt[self.M(l, i, j)] = self.h[l] * g
                        jt[self.jjkey(l, R[i], R[j])] = self.h[l] * g
                I = self.G.get((w, 0, a, b), Fr(0))
                mx = Lin(mt)
                if typ == '0': x = mx
                elif typ == 'i': x = ph[i].scale(I).add(mx, -1)
                elif typ == 'j': x = ph[j].scale(I).add(mx, -1)
                elif typ == 'Lo': x = mx.add(ph[i].add(ph[j]).add(Lin({}, {}, -1)).scale(I), -1)
                elif typ == 'U': x = Lin({('dl',): I}, jt, 0).add(mx, -1)
                else: raise ValueError(typ)
                ent[(a, b)] = x.scale(self.s[a] * self.s[b])
        return ('psd', (n, ent), ('sos', typ, w, i, j))

    def build(self):
        C = super().build()
        if self.trig:
            # triangle inequality F(x) + F(y) - F(x - y) <= delta (pointwise; K and K - x, K - y), averaged over rotations:
            # phi(a) + phi(b) - phi(c) <= 1 whenever a, b, c are side lengths of a (possibly degenerate) triangle.
            g = sorted(set(self.rgrid)); gs = set(g)
            for ia, a in enumerate(g):
                for b in g[ia:]:
                    for c in (a + b, b - a):
                        if c in gs:
                            C.append(('le', self.phi(a).add(self.phi(b)).add(self.phi(c), -1).add(Lin({}, {}, -1)), ('tri', str(a), str(b), str(c))))
        if self.D:
            types = self.sos.get("types", ["U", "Lo"])
            pairs = self.sos.get("pairs")
            for i in range(self.n):
                for j in range(i, self.n):
                    for typ in types:
                        if typ == 'j' and i == j: continue
                        if pairs is not None and [i, j, typ] not in pairs: continue
                        for w in (0, 1):
                            C.append(self.sos_cons(i, j, typ, w))
        self.cons = C
        return C


def make(cfg):
    # cfg "tri": true -> triangle inequalities on rgrid (above); cfg "tri": [[a, b], ...] (older format) or cfg "col": [[a, b], ...]
    # -> collinear inequalities phi(a) + phi(b) - phi(a + b) <= 1 of system.py
    tri = cfg.get("tri", False); col = cfg.get("col", [])
    if isinstance(tri, list): col = col + tri; tri = False
    return System2(cfg["d"], [Fr(x) for x in cfg["R"]], cfg["L"], cfg["K"], [Fr(x) for x in cfg["rgrid"]], cfg.get("Jmax"),
                   cfg.get("sos"), tri, [(Fr(a), Fr(b)) for a, b in col])
