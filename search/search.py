#!/usr/bin/env python3
"""search.py -- floating-point search for the anchored three-point relaxation (system.py): solves the discretised primal
with Clarabel and saves the dual multipliers.  Not part of the proof.  Written with AI Assistant.
usage: search.py CONFIG.json OUT.pkl     (env EXTRA=points.npy adds t grid points; SOPT solver options json)"""
import sys, os, json, math, time, pickle, numpy as np, scipy.sparse as sp, cvxpy as cp
from fractions import Fraction as Fr
from scipy.special import jv, gammaln
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import system as SY
log = lambda *a: print(*a, flush=True); T0 = time.time(); E = lambda k, v: os.environ.get(k, v)
cfg = json.load(open(sys.argv[1])); out = sys.argv[2]
d = cfg["d"]; S = SY.System(d, [Fr(x) for x in cfg["R"]], cfg["L"], cfg["K"], [Fr(x) for x in cfg["rgrid"]], cfg.get("Jmax"))
C = S.build(); nu = d / 2 - 1; J = S.J
CN = math.exp(gammaln(nu + 1) + nu * math.log(2))
g = cfg["tgrid"]
tg = np.concatenate([np.arange(g["t0"], g["t1"], g["dt"]), np.arange(g["t1"], g["t2"], g["dt2"]), np.geomspace(g["t2"], g["tfar"], g["nfar"])])
if E("EXTRA", ""): tg = np.concatenate([tg, np.load(E("EXTRA", ""))])
tg = np.unique(tg); nt = len(tg)
log("d %d n %d L %d K %d constraints %d nt %d" % (d, S.n, S.L, S.K, len(C), nt))
odd = (d % 2 == 1) and 2 * J == d - 1
AH = CN * math.sqrt(2 / math.pi) * float(cfg.get("AHF", 1.001)) if odd else 0.0
vid = {}
def V(v):
    if v not in vid: vid[v] = len(vid)
    return vid[v]
V(('dl',))
for c in C:
    if c[0] == 'psd':
        for x in c[1][1].values():
            for v in x.t: V(v)
    else:
        for v in c[1].t: V(v)
NV = len(vid); o_mu = NV; o_inf = NV + nt; o_ep = o_inf + 1; NX = o_ep + (2 if odd else 0)
cache = {}
def jt(l, z):
    z = np.asarray(z, float); o = np.empty_like(z); s = z < 1e-9
    o[~s] = CN * jv(nu + l, z[~s]) / z[~s] ** nu; o[s] = 1.0 if l == 0 else 0.0; return o
def basis(b):
    if b in cache: return cache[b]
    if b[0] == 'one': v = np.ones(nt); vi = (1.0, 1.0, 1.0)
    elif b[0] == 'om': v = jt(0, float(b[1]) * tg); vi = (0.0, 0.0, 0.0)
    elif b[0] == 'h':
        v = tg ** b[1] * jt(b[1], tg); vi = (0.0, AH, -AH) if (odd and b[1] == J) else (0.0, 0.0, 0.0)
    else: v = jt(b[1], float(b[2]) * tg) * jt(b[1], float(b[3]) * tg); vi = (0.0, 0.0, 0.0)
    cache[b] = (v, vi); return cache[b]
def row(x):
    cols = [vid[v] for v in x.t]; vals = [float(c) for c in x.t.values()]
    dense = np.zeros(nt); inf = [0.0, 0.0, 0.0]
    for b, cf in x.m.items():
        v, vi = basis(b); f = float(cf); dense += f * v
        for k in range(3): inf[k] += f * vi[k]
    return cols, vals, dense, inf, float(x.c)
def put(Rr, Rc, Rv, k, cols, vals, dense, inf, w=1.0):
    Rr += [k] * len(cols); Rc += cols; Rv += [w * v for v in vals]
    nz = np.nonzero(dense)[0]; Rr += [k] * len(nz); Rc += list(o_mu + nz); Rv += list(w * dense[nz])
    Rr.append(k); Rc.append(o_inf); Rv.append(w * inf[0])
    if odd:
        Rr += [k, k]; Rc += [o_ep, o_ep + 1]; Rv += [w * inf[1], w * inf[2]]
EQ = ([], [], [], [], []); LE = ([], [], [], [], [])
psd = []
for ci, c in enumerate(C):
    if c[0] == 'psd': psd.append(ci); continue
    cols, vals, dense, inf, c0 = row(c[1])
    T = EQ if c[0] == 'eq' else LE
    k = len(T[3]); put(T[0], T[1], T[2], k, cols, vals, dense, inf); T[3].append(-c0); T[4].append(ci)
Aeq = sp.csr_matrix((EQ[2], (EQ[0], EQ[1])), shape=(len(EQ[3]), NX)); beq = np.array(EQ[3])
Ale = sp.csr_matrix((LE[2], (LE[0], LE[1])), shape=(len(LE[3]), NX)); ble = np.array(LE[3])
x = cp.Variable(NX)
ceq = Aeq @ x == beq; cle = Ale @ x <= ble; cmu = x[o_mu:] >= 0
cons = [ceq, cle, cmu]; cps = []
EPS = float(E("EPS", "1e-8"))
for ci in psd:
    m, ent = C[ci][1]
    r_, c_, v_ = [], [], []; c0 = np.zeros(m * m)
    for (a, b), xx in ent.items():
        cols, vals, dense, inf, k0 = row(xx)
        for (p, q) in {(a, b), (b, a)}:
            put(r_, c_, v_, p * m + q, cols, vals, dense, inf); c0[p * m + q] += k0
    G = sp.csr_matrix((v_, (r_, c_)), shape=(m * m, NX))
    Mx = cp.reshape(G @ x + c0, (m, m), order="C")
    con = (Mx + Mx.T) / 2 + EPS * np.eye(m) >> 0; cons.append(con); cps.append((ci, con))
prob = cp.Problem(cp.Maximize(x[vid[('dl',)]]), cons)
log("built (%.0fs)" % (time.time() - T0))
prob.solve(solver="CLARABEL", **json.loads(E("SOPT", '{"static_regularization_constant": 1e-7, "max_iter": 400}')))
dl = float(x.value[vid[('dl',)]])
log("status %s delta %.10f 1/delta %.4f minf %.2e (%.0fs)" % (prob.status, dl, 1 / dl, x.value[o_inf], time.time() - T0))
mult = {"cfg": cfg, "delta": dl, "eq": {}, "le": {}, "psd": {}}
for k, ci in enumerate(EQ[4]): mult["eq"][ci] = float(ceq.dual_value[k])
lv = cle.dual_value
for k, ci in enumerate(LE[4]):
    if lv[k] > 0: mult["le"][ci] = float(lv[k])
for ci, con in cps: mult["psd"][ci] = np.array(con.dual_value)
# float identity S = sum y*eq + sum lam*le - sum <Z, Mat>; report G_dl, max |G_v| and g on a dense grid
Gt = {}; Gm = {}; C0 = 0.0
def acc(xx, w):
    global C0
    for v, cf in xx.t.items(): Gt[v] = Gt.get(v, 0.0) + w * float(cf)
    for b, cf in xx.m.items(): Gm[b] = Gm.get(b, 0.0) + w * float(cf)
    C0 += w * float(xx.c)
for ci, y in mult["eq"].items(): acc(C[ci][1], y)
for ci, y in mult["le"].items(): acc(C[ci][1], y)
for ci, Z in mult["psd"].items():
    m, ent = C[ci][1]
    for (a, b), xx in ent.items(): acc(xx, -(Z[a, b] if a == b else Z[a, b] + Z[b, a]))
Gd = Gt.pop(('dl',), 0.0)
log("C0 %.6g G_dl %.6g bound %.10f max|G_v| %.2e" % (C0, Gd, -C0 / Gd, max(abs(v) for v in Gt.values())))
mult["Gm"] = Gm
dense = np.concatenate([np.arange(0.002, 100, 0.002), np.arange(100, 2000, 0.02)])
gv = np.zeros(len(dense))
for b, cf in Gm.items():
    if b[0] == 'one': gv += cf
    elif b[0] == 'om': gv += cf * jt(0, float(b[1]) * dense)
    elif b[0] == 'h': gv += cf * dense ** b[1] * jt(b[1], dense)
    else: gv += cf * jt(b[1], float(b[2]) * dense) * jt(b[1], float(b[3]) * dense)
bad = np.where(gv < -1e-10)[0]
loc = bad[(gv[bad] <= np.roll(gv, 1)[bad]) & (gv[bad] <= np.roll(gv, -1)[bad])]
viol = sorted([(float(gv[k]), float(dense[k])) for k in loc])
mult["viol"] = viol; mult["gmin"] = float(gv.min())
log("dense check: min g %.3e, %d local violations, worst %s" % (gv.min(), len(viol), viol[:3]))
pickle.dump(mult, open(out, "wb")); log("saved", out)
if viol:
    old = list(np.load(E("EXTRA", ""))) if E("EXTRA", "") else []
    np.save(out + ".extra.npy", np.array(sorted(set(old + [t + dd for _, t in viol for dd in (-0.01, 0.0, 0.01)]))))
