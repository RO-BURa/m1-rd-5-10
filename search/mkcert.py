#!/usr/bin/env python3
"""mkcert.py -- round the multipliers of search.py to rationals and write cert.json.
Matrices are made strictly positive definite; then the residual coefficients of the M variables of degree l <= K are
cancelled exactly with the Bernstein multipliers (constraints B0: -s <= 0 and Bi: s - phi_i Ib <= 0), whose s-functionals
span the degree-<=K part for each pair of radii.
usage: mkcert.py IN.pkl OUT.json ETA [SCALE_EXP]   Not part of the proof.  Written with AI Assistant."""
import sys, os, json, pickle, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import system as SY
m = pickle.load(open(sys.argv[1], "rb")); out = sys.argv[2]; eta = sys.argv[3]
D = 10 ** int(sys.argv[4] if len(sys.argv) > 4 else 15)
cfg = m["cfg"]
S = SY.System(cfg["d"], [Fr(x) for x in cfg["R"]], cfg["L"], cfg["K"], [Fr(x) for x in cfg["rgrid"]], cfg.get("Jmax"))
C = S.build(); idx = {C[ci][2]: ci for ci in range(len(C))}
rnd = lambda x: Fr(round(x * D), D)
eq = {ci: rnd(y) for ci, y in m["eq"].items()}
le = {ci: rnd(y) for ci, y in m["le"].items() if round(y * D) > 0}
psd = {}
for ci, Z in m["psd"].items():
    Z = (Z + Z.T) / 2; w, U = np.linalg.eigh(Z); w = np.maximum(w, 0)
    Z = (U * w) @ U.T + 1e-13 * np.eye(len(w)) * max(1.0, abs(Z).max())
    psd[ci] = [[rnd(Z[min(a, b), max(a, b)]) for b in range(len(w))] for a in range(len(w))]
def residual():
    G = {}
    def acc(x, w):
        for v, c in x.t.items(): G[v] = G.get(v, 0) + w * c
    for ci, y in eq.items(): acc(C[ci][1], y)
    for ci, y in le.items(): acc(C[ci][1], y)
    for ci, Z in psd.items():
        for (a, b), x in C[ci][1][1].items(): acc(x, -(Z[a][b] if a == b else 2 * Z[a][b]))
    return G
G = residual()
print("before: sum |G_v|/h_l = %.3e" % float(sum(abs(c) / S.h[v[1]] for v, c in G.items() if v[0] == 'M')))
K = S.K
A = [[S.h[l] * S.e[a][l] for a in range(K + 1)] for l in range(K + 1)]
def solve(A, r):
    n = len(r); Mx = [A[i][:] + [r[i]] for i in range(n)]
    for k in range(n):
        p = next(i for i in range(k, n) if Mx[i][k] != 0); Mx[k], Mx[p] = Mx[p], Mx[k]
        for i in range(n):
            if i != k and Mx[i][k] != 0:
                f = Mx[i][k] / Mx[k][k]; Mx[i] = [x - f * y for x, y in zip(Mx[i], Mx[k])]
    return [Mx[i][n] / Mx[i][i] for i in range(n)]
for i in (range(S.n) if os.environ.get("CORRECT", "0") == "1" else []):
    for j in range(i, S.n):
        r = [G.get(S.M(l, i, j), Fr(0)) for l in range(K + 1)]
        if not any(r): continue
        beta = solve(A, r)
        for a, bt in enumerate(beta):
            if bt > 0: ci = idx[('B0', i, j, a)]; le[ci] = le.get(ci, 0) + bt
            elif bt < 0: ci = idx[('Bi', i, j, a)]; le[ci] = le.get(ci, 0) - bt
G = residual()
print("after:  sum |G_v|/h_l = %.3e" % float(sum(abs(c) / S.h[v[1]] for v, c in G.items() if v[0] == 'M')))
key = lambda ci: json.dumps(C[ci][2])
cert = {"cfg": cfg, "eta": eta, "eq": {key(ci): str(y) for ci, y in eq.items()}, "le": {key(ci): str(y) for ci, y in le.items()},
        "psd": {key(ci): [[str(x) for x in row] for row in Z] for ci, Z in psd.items()}}
json.dump(cert, open(out, "w"))
print("wrote", out, len(cert["eq"]), len(cert["le"]), len(cert["psd"]))
