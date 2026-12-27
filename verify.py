#!/usr/bin/env python3
"""verify.py -- exact verifier for the anchored three-point bound on m1(R^d) (constraint system system2.py: system.py
plus moment-matrix (SOS) forms of the Boolean inequalities and triangle inequalities).  Written with AI Assistant.
usage: python3 verify.py cert.json            (needs python-flint; the constraint system is in system2.py, built on system.py)
                                     env TT overrides the end T of the covering (the tail bound is proved from T on)

Argument.  Every constraint of system2.py (and system.py) holds for the (normalised) data of a periodic compact set avoiding an interval
of distances around 1.  With multipliers y (equalities), lam >= 0 (inequalities 'expr <= 0') and Z >= 0 (constraints
'Mat >= 0'), the combination
   S = sum y expr_eq + sum lam expr_le - sum <Z, Mat>
is <= 0 for that data.  Expanding,  S = C0 + G_dl delta + sum_v G_v M_v + int g(t) dmu(t).
The verifier checks exactly that every Z is positive definite (rational LDL^T) and G_dl > 0, bounds |M_l[i,j]| <= 1/h_l,
and proves g(t) >= -eta for all t > 0 (ball arithmetic: second-order Taylor covering of [0, T] with a ball enclosure of g'' and an explicit tail
bound on [T, inf) from Nicholson's formula: x (J_mu^2 + Y_mu^2)(x) is decreasing for mu > 1/2, Watson 13.74).  Since
mu >= 0 has total mass <= 1,
   delta <= (-C0 + sum |G_v|/h_l + eta) / G_dl.
For d >= 5, m1(R^d) is the supremum of such delta (Davies, arXiv:2610.12301, proof of Theorem 8.1), and chi(R^d) =
chi_m(R^d) >= ceil(1/bound) (Davies, Theorem 1.1)."""
import sys, os, json, time, math
from fractions import Fraction as Fr
from flint import arb, ctx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import system2 as SY
ctx.prec = 128
log = lambda *a: print(*a, flush=True); T0 = time.time()
cert = json.load(open(sys.argv[1])); cfg = cert["cfg"]; eta = Fr(cert["eta"])
d = cfg["d"]
S = SY.make(cfg)
C = S.build(); byname = {json.dumps(c[2]): c for c in C}
log("d = %d, radii %d, L = %d, K = %d, constraints %d" % (d, S.n, S.L, S.K, len(C)))

def ldl_pd(Z):
    """exact: True iff the symmetric rational matrix Z is positive definite"""
    n = len(Z); A = [row[:] for row in Z]
    for k in range(n):
        if A[k][k] <= 0: return False
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            if f:
                for j in range(k, n): A[i][j] -= f * A[k][j]
    return True

Gt, Gm = {}, {}; C0 = Fr(0)
def acc(x, w):
    global C0
    for v, c in x.t.items(): Gt[v] = Gt.get(v, 0) + w * c
    for b, c in x.m.items(): Gm[b] = Gm.get(b, 0) + w * c
    C0 += w * x.c
for k, y in cert["eq"].items():
    c = byname[k]; assert c[0] == 'eq'; acc(c[1], Fr(y))
for k, y in cert["le"].items():
    c = byname[k]; assert c[0] == 'le'; y = Fr(y); assert y >= 0; acc(c[1], y)
for k, Zs in cert["psd"].items():
    c = byname[k]; assert c[0] == 'psd'; m, ent = c[1]
    Z = [[Fr(x) for x in row] for row in Zs]
    assert len(Z) == m and all(Z[a][b] == Z[b][a] for a in range(m) for b in range(m)), "Z not symmetric"
    assert ldl_pd(Z), "Z not positive definite: %s" % k
    for (a, b), x in ent.items(): acc(x, -(Z[a][b] if a == b else 2 * Z[a][b]))
log("multipliers: %d eq, %d le, %d psd (all matrices positive definite)  (%.0fs)" % (len(cert["eq"]), len(cert["le"]), len(cert["psd"]), time.time() - T0))
Gdl = Gt.pop(('dl',), Fr(0)); assert Gdl > 0
res = Fr(0)
for v, c in Gt.items():
    assert v[0] == 'M'; res += abs(c) / S.h[v[1]]
log("G_dl = %.12f, C0 = %.12e, residual sum |G_v|/h_l = %.3e" % (float(Gdl), float(C0), float(res)))
Gm = {b: c for b, c in Gm.items() if c != 0}

# ---- g(t) >= -eta for all t > 0
nu = S.nu; A = lambda q: arb(Fr(q).numerator) / arb(Fr(q).denominator)
NU = A(nu); CN = (NU + 1).gamma() * arb(2) ** NU
one = Gm.pop(('one',), Fr(0))
# needs: radius -> set of orders mu = nu + k (k integer >= 0)
need = {}
def addneed(r, k0):
    need.setdefault(Fr(r), set()).update([k0, k0 + 1, k0 + 2])
# every basis is a product of "radial forms" f(t) = sum coef t^m u_{nu+k}(alpha t), u_mu(z) = J_mu(z)/z^mu;
# d/dt [t^m u_mu(alpha t)] = m t^(m-1) u_mu(alpha t) - alpha^2 t^(m+1) u_{mu+1}(alpha t)   (u_mu'(z) = -z u_{mu+1}(z))
def dform(f, alpha2):
    out = []
    for (c, m, k) in f:
        if m: out.append((c * m, m - 1, k))
        out.append((-c * alpha2, m + 1, k + 1))
    return out
forms = []   # (coef, [(radius, [f, f', f''])...])
for b, c in Gm.items():
    if b[0] == 'om': facs = [(Fr(b[1]), [(CN, 0, 0)])]; addneed(b[1], 0)
    elif b[0] == 'h': facs = [(Fr(1), [(CN, 2 * b[1], b[1])])]; addneed(1, b[1])
    else:
        l = b[1]; facs = []
        for r in (b[2], b[3]): facs.append((Fr(r), [(CN * A(r) ** l, l, l)])); addneed(r, l)
    fl = []
    for r, f in facs:
        a2 = A(r) ** 2; f1 = dform(f, a2); f2 = dform(f1, a2); fl.append((r, [f, f1, f2]))
    forms.append((A(c), fl))
need = {r: sorted(ks) for r, ks in need.items()}
radA = {r: A(r) for r in need}
oneA = A(one); etaA = A(eta)
def u(mu_k, z):
    """u_mu(z) = J_mu(z)/z^mu, mu = nu + k, z a ball with z >= 0"""
    mu = NU + mu_k
    if z.upper() < 3:
        return (-(z * z) / 4).hypgeom_0f1(mu + 1) / (arb(2) ** mu * (mu + 1).gamma())
    zm = z.mid(); val = zm.bessel_j(mu) / zm ** mu
    if z.rad() == 0: return val
    # mean value theorem: u_mu' = -z u_{mu+1}, and |u_m(x)| <= min(1/(2^m Gamma(m+1)), x^-m)  (|J_m(x)| <= (x/2)^m/Gamma(m+1), |J_m| <= 1)
    lo = arb(z.lower()); hi = arb(z.upper()); assert lo > 0
    m1 = mu + 1; bd = hi * min((1 / (arb(2) ** m1 * (m1 + 1).gamma())).upper(), (lo ** (-m1)).upper())
    return val + arb(0, (arb(z.rad()) * bd).upper())
def gval(t, orders):
    """returns {order: enclosure of g^(order)(t)} for order in orders (subset of 0, 1, 2)"""
    U = {r: {k: u(k, radA[r] * t) for k in ks} for r, ks in need.items()}
    pw = {}
    def tp(m):
        if m not in pw: pw[m] = t ** m
        return pw[m]
    def ev(f, Ur): return sum((c * tp(m) * Ur[k] for (c, m, k) in f), arb(0))
    out = {o: (oneA if o == 0 else arb(0)) for o in orders}
    for c, fl in forms:
        vals = [[ev(f, U[r]) for f in fs] for r, fs in fl]
        for o in orders:
            if len(vals) == 1: v = vals[0][o]
            else:
                (a0, a1, a2), (b0, b1, b2) = vals
                v = [a0 * b0, a1 * b0 + a0 * b1, a2 * b0 + 2 * a1 * b1 + a0 * b2][o]
            out[o] += c * v
    return out
TT = Fr(os.environ.get("TT", cert["cfg"].get("T", 400))); W0 = Fr(cert["cfg"].get("W0", "1/10"))
# tail bound on [T, inf)
def Bmu(k, a):
    x = a * A(TT); mu = NU + k
    M2 = x.bessel_j(mu) ** 2 + x.bessel_y(mu) ** 2
    return (x * M2).sqrt()        # sup_{z >= x} z^(1/2) |J_mu(z)| <= this  (mu > 1/2)
assert nu > Fr(1, 2)
tail = arb(0); TA = A(TT)
hhalf = (d % 2 == 1)
if hhalf:
    # d odd: nu = n0 + 1/2 and t^(j-nu) J_{nu+j}(t) is elementary (DLMF 10.49.2):
    # J_{n+1/2}(t) = sqrt(2/(pi t)) [sin(t - n pi/2) sum_{k even} (-1)^(k/2) a_k(n) t^-k + cos(t - n pi/2) sum_{k odd} (-1)^((k-1)/2) a_k(n) t^-k],
    # a_k(n) = (n+k)! / (k! (n-k)! 2^k).  So sum_j c_j h_j(t) = CN sqrt(2/pi) [alpha(s) sin t + beta(s) cos t], s = 1/t,
    # and |.| <= CN sqrt(2/pi) sqrt(alpha^2 + beta^2); alpha^2 + beta^2 = sum gamma_k s^k <= gamma_0 + sum_{k>=1} |gamma_k| T^-k.
    from math import factorial
    n0 = int(nu - Fr(1, 2)); deg = 4 * (n0 + S.J) + 4
    al = [Fr(0)] * deg; be = [Fr(0)] * deg
    for b, c in Gm.items():
        if b[0] != 'h': continue
        j = b[1]; n = n0 + j; q = n0 + 1 - j; assert q >= 0
        cn, sn = [(1, 0), (0, 1), (-1, 0), (0, -1)][n % 4]
        for k in range(n + 1):
            ak = Fr(factorial(n + k), factorial(k) * factorial(n - k) * 2 ** k)
            if k % 2 == 0: P_, Q_ = (-1) ** (k // 2) * ak, 0
            else: P_, Q_ = 0, (-1) ** ((k - 1) // 2) * ak
            al[q + k] += c * (cn * P_ + sn * Q_); be[q + k] += c * (-sn * P_ + cn * Q_)
    gam = [Fr(0)] * (2 * deg)
    for i in range(deg):
        for j_ in range(deg): gam[i + j_] += al[i] * al[j_] + be[i] * be[j_]
    gb = gam[0] + max(Fr(0), gam[1] / TT) + sum(abs(x) / TT ** k for k, x in enumerate(gam) if k >= 2)
    log("odd d: gamma_1/gamma_0 = %.4f" % float(gam[1] / gam[0]))
    amp = CN * (arb(2) / arb.pi()).sqrt() * A(gb).sqrt()
    log("odd d: asymptotic amplitude of the derivative terms <= %s (leading %s)" % (amp.upper(), (CN * (arb(2) / arb.pi()).sqrt() * A(gam[0]).sqrt()).mid()))
    tail += amp
cf = {b: A(c) for b, c in Gm.items()}
for b, c in cf.items():
    if hhalf and b[0] == 'h': continue
    if b[0] == 'om':
        a = radA[b[1]]; bd = CN * Bmu(0, a) * (a * TA) ** (-(NU + arb(1) / 2))
    elif b[0] == 'h':
        j = b[1]; bd = CN * Bmu(j, arb(1)) * TA ** (arb(j) - NU - arb(1) / 2); assert Fr(j) - nu - Fr(1, 2) <= 0
    else:
        a, bb = radA[b[2]], radA[b[3]]
        bd = CN * CN * Bmu(b[1], a) * Bmu(b[1], bb) * (a * bb) ** (-(NU + arb(1) / 2)) * TA ** (-(2 * NU + 1))
    tail += abs(c) * bd
tail_lb = oneA - tail
log("tail t >= %s: g >= %s (need >= -eta = %.3e)" % (TT, (tail_lb.lower()), -float(eta)))
assert (tail_lb + etaA).lower() >= 0, "tail bound fails"
# covering of [0, T]
assert (TT / W0).denominator == 1
stack = [(Fr(k) * W0, Fr(k + 1) * W0) for k in range(int(TT / W0) - 1, -1, -1)]
nint = 0; gmin = None; minw = Fr(1)
while stack:
    t0, t1 = stack.pop(); tm = (t0 + t1) / 2; w = (t1 - t0) / 2
    pt = gval(A(tm), (0, 1)); g0 = pt[0]; ball = A(tm) + arb(0, float(w) * (1 + 1e-9))
    g2 = gval(ball, (2,))[2]
    lbb = g0 - A(w) * abs(pt[1]) - A(w) * A(w) * abs(g2) / 2     # second-order Taylor bound on [tm - w, tm + w]
    lb = float(lbb.lower())
    if (lbb + etaA).lower() >= 0:
        nint += 1; minw = min(minw, t1 - t0)
        lo = float(g0.lower()); gmin = lo if gmin is None else min(gmin, lo)
        if nint % 2000 == 0: log("  %d intervals, at t = %.2f, min g(mid) = %.3e (%.0fs)" % (nint, float(t1), gmin, time.time() - T0))
        continue
    if t1 - t0 < Fr(1, 10 ** 7): raise SystemExit("FAIL: g < -eta near t = %.8f (lb %.3e)" % (float(tm), lb))
    stack.append((tm, t1)); stack.append((t0, tm))
log("covering of [0, %s]: %d intervals (smallest width %.2e), min g at midpoints %.4e  (%.0fs)" % (TT, nint, float(minw), gmin, time.time() - T0))
bound = (-C0 + res + eta) / Gdl
up = math.ceil(float(bound) * 1e10 * (1 + 1e-12)) / 1e10
q = math.ceil(1 / Fr(bound))
log("RESULT: d = %d: m1(R^%d) <= %s <= %.10f ; chi(R^%d) = chi_m(R^%d) >= %d" % (d, d, "exact", up, d, d, q))
assert Fr(up) >= bound and 1 / Fr(bound) > q - 1
