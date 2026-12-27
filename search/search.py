#!/usr/bin/env python3
"""search.py -- floating-point search for system2.py (anchored three-point relaxation with SOS forms).
Not part of the proof.  Written with AI Assistant.
Differences from search.py: every mu-basis integral int b(t) dmu is a variable w_b with one dense equality row
(all other rows are sparse), and the M_l variables are scaled by h_l (internal variable h_l M_l).
usage: search.py CONFIG.json OUT.pkl   (env EXTRA=points.npy, SOPT solver options json, EPS psd shift)"""
import sys, os, json, math, time, pickle, numpy as np, scipy.sparse as sp, cvxpy as cp
from fractions import Fraction as Fr
from scipy.special import jv, gammaln
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import system2 as S2
log = lambda *a: print(*a, flush=True); T0 = time.time(); E = lambda k, v: os.environ.get(k, v)
cfg = json.load(open(sys.argv[1])); out = sys.argv[2]
d = cfg["d"]; S = S2.make(cfg)
C = S.build(); nu = d / 2 - 1; J = S.J
CN = math.exp(gammaln(nu + 1) + nu * math.log(2))
g = cfg["tgrid"]
tg = np.concatenate([np.arange(g["t0"], g["t1"], g["dt"]), np.arange(g["t1"], g["t2"], g["dt2"]), np.geomspace(g["t2"], g["tfar"], g["nfar"])])
if E("EXTRA", ""): tg = np.concatenate([tg, np.load(E("EXTRA", ""))])
tg = np.unique(tg); nt = len(tg)
log("d %d n %d L %d K %d D %d constraints %d nt %d" % (d, S.n, S.L, S.K, S.D, len(C), nt))
odd = (d % 2 == 1) and 2 * J == d - 1
AH = CN * math.sqrt(2 / math.pi) * float(cfg.get("AHF", 1.001)) if odd else 0.0
vid = {}; bid = {}
def V(v):
    if v not in vid: vid[v] = len(vid)
def B(b):
    if b not in bid: bid[b] = len(bid)
V(('dl',))
def scan(x):
    for v in x.t: V(v)
    for b in x.m: B(b)
for c in C:
    if c[0] == 'psd':
        for x in c[1][1].values(): scan(x)
    else: scan(c[1])
NV = len(vid); NB = len(bid)
o_b = NV; o_mu = NV + NB; o_inf = o_mu + nt; o_ep = o_inf + 1; NX = o_ep + (2 if odd else 0)
colscale = np.ones(NV)
for v, k in vid.items():
    if v[0] == 'M': colscale[k] = 1.0 / float(S.h[v[1]])
def jt(l, z):
    z = np.asarray(z, float); o = np.empty_like(z); s = z < 1e-9
    o[~s] = CN * jv(nu + l, z[~s]) / z[~s] ** nu; o[s] = 1.0 if l == 0 else 0.0; return o
def basis(b):
    if b[0] == 'one': v = np.ones(nt); vi = (1.0, 1.0, 1.0)
    elif b[0] == 'om': v = jt(0, float(b[1]) * tg); vi = (0.0, 0.0, 0.0)
    elif b[0] == 'h':
        v = tg ** b[1] * jt(b[1], tg); vi = (0.0, AH, -AH) if (odd and b[1] == J) else (0.0, 0.0, 0.0)
    else: v = jt(b[1], float(b[2]) * tg) * jt(b[1], float(b[3]) * tg); vi = (0.0, 0.0, 0.0)
    return v, vi
def row(x):
    cols = [vid[v] for v in x.t] + [o_b + bid[b] for b in x.m]
    vals = [float(c) * colscale[vid[v]] for v, c in x.t.items()] + [float(c) for c in x.m.values()]
    return cols, vals, float(x.c)
# J rows: w_b - int b dmu = 0
Jr, Jc, Jv = [], [], []
for b, k in bid.items():
    v, vi = basis(b); nz = np.nonzero(v)[0]
    Jr += [k] * (1 + len(nz)); Jc += [o_b + k] + list(o_mu + nz); Jv += [1.0] + list(-v[nz])
    Jr.append(k); Jc.append(o_inf); Jv.append(-vi[0])
    if odd: Jr += [k, k]; Jc += [o_ep, o_ep + 1]; Jv += [-vi[1], -vi[2]]
AJ = sp.csr_matrix((Jv, (Jr, Jc)), shape=(NB, NX))
log("J rows %d nnz %d" % (NB, AJ.nnz))
EQ = ([], [], [], [], []); LE = ([], [], [], [], [])
psd = []
for ci, c in enumerate(C):
    if c[0] == 'psd': psd.append(ci); continue
    cols, vals, c0 = row(c[1])
    T = EQ if c[0] == 'eq' else LE
    k = len(T[3]); T[0].extend([k] * len(cols)); T[1].extend(cols); T[2].extend(vals); T[3].append(-c0); T[4].append(ci)
Aeq = sp.csr_matrix((EQ[2], (EQ[0], EQ[1])), shape=(len(EQ[3]), NX)); beq = np.array(EQ[3])
Ale = sp.csr_matrix((LE[2], (LE[0], LE[1])), shape=(len(LE[3]), NX)); ble = np.array(LE[3])
x = cp.Variable(NX)
cJ = AJ @ x == 0; ceq = Aeq @ x == beq; cle = Ale @ x <= ble; cmu = x[o_mu:] >= 0
cons = [cJ, ceq, cle, cmu]; cps = []
EPS = float(E("EPS", "1e-8"))
for ci in psd:
    m, ent = C[ci][1]
    r_, c_, v_ = [], [], []; c0 = np.zeros(m * m)
    for (a, b), xx in ent.items():
        cols, vals, k0 = row(xx)
        for (p, q) in {(a, b), (b, a)}:
            r_ += [p * m + q] * len(cols); c_ += cols; v_ += vals; c0[p * m + q] += k0
    G = sp.csr_matrix((v_, (r_, c_)), shape=(m * m, NX))
    Mx = cp.reshape(G @ x + c0, (m, m), order="C")
    con = (Mx + Mx.T) / 2 + EPS * np.eye(m) >> 0; cons.append(con); cps.append((ci, con))
prob = cp.Problem(cp.Maximize(x[vid[('dl',)]]), cons)
log("built (%.0fs), psd blocks %d" % (time.time() - T0, len(psd)))
prob.solve(solver="CLARABEL", verbose=E("VERB", "0") == "1",
           **json.loads(E("SOPT", '{"static_regularization_constant": 1e-7, "max_iter": 400}')))
dl = float(x.value[vid[('dl',)]])
log("status %s delta %.10f 1/delta %.4f minf %.2e (%.0fs)" % (prob.status, dl, 1 / dl, x.value[o_inf], time.time() - T0))
mult = {"cfg": cfg, "delta": dl, "eq": {}, "le": {}, "psd": {}}
for k, ci in enumerate(EQ[4]): mult["eq"][ci] = float(ceq.dual_value[k])
lv = cle.dual_value
for k, ci in enumerate(LE[4]):
    if lv[k] > 0: mult["le"][ci] = float(lv[k])
for ci, con in cps: mult["psd"][ci] = np.array(con.dual_value)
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
res = sum(abs(v) / float(S.h[k[1]]) for k, v in Gt.items())
log("C0 %.6g G_dl %.6g bound %.10f res %.2e" % (C0, Gd, -C0 / Gd, res))
mult["Gm"] = Gm
dense = np.concatenate([np.arange(0.002, 100, 0.002), np.arange(100, 2000, 0.02)])
gv = np.zeros(len(dense)); jc = {}
def jd(l, r):
    if (l, r) not in jc: jc[(l, r)] = jt(l, float(r) * dense)
    return jc[(l, r)]
for b, cf in Gm.items():
    if abs(cf) < 1e-16: continue
    if b[0] == 'one': gv += cf
    elif b[0] == 'om': gv += cf * jd(0, b[1])
    elif b[0] == 'h': gv += cf * dense ** b[1] * jt(b[1], dense)
    else: gv += cf * jd(b[1], b[2]) * jd(b[1], b[3])
bad = np.where(gv < -1e-10)[0]
loc = bad[(gv[bad] <= np.roll(gv, 1)[bad]) & (gv[bad] <= np.roll(gv, -1)[bad])]
viol = sorted([(float(gv[k]), float(dense[k])) for k in loc])
mult["viol"] = viol; mult["gmin"] = float(gv.min())
log("dense check: min g %.3e, %d local violations, worst %s" % (gv.min(), len(viol), viol[:3]))
pickle.dump(mult, open(out, "wb")); log("saved", out)
if viol:
    old = list(np.load(E("EXTRA", ""))) if E("EXTRA", "") else []
    np.save(out + ".extra.npy", np.array(sorted(set(old + [t + dd for _, t in viol for dd in (-0.01, 0.0, 0.01)]))))
