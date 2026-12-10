#!/usr/bin/env python3
"""
wsc_grid_checks.py
Radical Blueprinting Research (RBR) audit verifier for the OpenAI Math Release
preprint "Witnessed symmetric choice is strictly stronger than choiceless
polynomial time with counting" (OpenAI, September 24, 2026).

All source papers are unrefereed preprints. This audit is automated triage,
not verification of correctness.

What this script does
---------------------
It rebuilds the paper's finite objects from their printed definitions and
tests every finite or algorithmic claim that can be tested on small boxes.
It does not import any code from the paper (none was released with it).

Groups (statement numbers follow the PDF):
  geometry   Sec 3.1: face boundaries (3.1), local bounds (3.2), Lemma 3.1 (3.7)
             size formula, closed form for N_L, and its stated bounds.
  heisenberg Lemma 3.2 and Prop 3.3: group law (3.9), commutator (3.10), the
             action h_{a,k} on the full L=2 structure (all eight relations,
             both charges), faithfulness, homomorphism property.
  sentence   Secs 4 and 5 on the full relational L=2 structure, both
             charges: block recovery, resolving tuples (Lemma 5.1),
             face matching (Lemma 5.2), candidate sets (5.3), the cycle
             relation equals h_{0,k} (Prop 5.3), witnesses g = c o l for
             every candidate pair along complete selection paths, and the
             tree-elimination output test (Lemma 4.1, Thm 5.5).
  linear     Coordinate-level version of Thm 5.5 for L = 3..6, Lemma 5.4
             (tree divergence), Lemma 7.4 (partial-flow extension).
  support    Lemma 6.2 (sparse cochain representatives) and the rank
             claim inside Prop 6.3.
  boundary   Lemma 7.1 (exhaustive for L = 2, sampled for L = 3, 4).
  constants  The constants B, block bounds, and the size of L needed for
             Lemma 7.2 and Corollary 7.6 at sample (q, m).

Usage:
  python wsc_grid_checks.py                 # everything (about 1 to 3 minutes)
  python wsc_grid_checks.py --only geometry,linear
  python wsc_grid_checks.py --json results.json --seed 7
Exit status 0 only when every check passes.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import platform
import random
import sys
import time
from collections import defaultdict, deque

import numpy as np

P3 = 3
HALF = 2  # 1/2 in F_3

RESULTS = []


def record(group, name, ok, detail=""):
    RESULTS.append({"group": group, "check": name, "passed": bool(ok), "detail": str(detail)})
    print(f"[{'PASS' if ok else 'FAIL'}] {group}: {name}" + (f"  ({detail})" if detail else ""), flush=True)


# ----------------------------------------------------------------------------
# F_3 linear algebra
# ----------------------------------------------------------------------------
def rank_mod3(M):
    A = np.array(M, dtype=np.int64) % 3
    if A.size == 0:
        return 0
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c]:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        A[r] = (A[r] * A[r, c]) % 3  # inverse of 1 is 1, of 2 is 2
        for i in range(rows):
            if i != r and A[i, c]:
                A[i] = (A[i] - A[i, c] * A[r]) % 3
        r += 1
        if r == rows:
            break
    return r


def solvable_mod3(M, b):
    M = np.array(M, dtype=np.int64) % 3
    b = np.array(b, dtype=np.int64).reshape(-1, 1) % 3
    return rank_mod3(M) == rank_mod3(np.hstack([M, b]))


def omega(p, q):
    return (p[0] * q[1] - p[1] * q[0]) % 3


# ----------------------------------------------------------------------------
# Box geometry (Section 3.1)
# ----------------------------------------------------------------------------
class Box:
    def __init__(self, L):
        self.L = L
        self.V = [v for v in itertools.product(range(L), repeat=3)]
        self.vidx = {v: i for i, v in enumerate(self.V)}
        self.E = []  # (tail, direction)
        for v in self.V:
            for d in range(3):
                if v[d] + 1 < L:
                    self.E.append((v, d))
        self.eidx = {e: i for i, e in enumerate(self.E)}
        self.F = []  # (lower corner, a, b), a < b
        for v in self.V:
            for a, b in ((0, 1), (0, 2), (1, 2)):
                if v[a] + 1 < L and v[b] + 1 < L:
                    self.F.append((v, a, b))
        self.fidx = {f: i for i, f in enumerate(self.F)}
        # boundary vectors c^f (dict edge -> coefficient)
        self.c = []
        for (v, a, b) in self.F:
            va = add(v, a)
            vb = add(v, b)
            self.c.append({(v, a): 1, (va, b): 1, (vb, a): -1, (v, b): -1})
        self.Fe = defaultdict(list)
        for fi, cf in enumerate(self.c):
            for e in cf:
                self.Fe[e].append(fi)
        self.Fv = defaultdict(list)
        for fi, (v, a, b) in enumerate(self.F):
            for w in (v, add(v, a), add(v, b), add(add(v, a), b)):
                self.Fv[w].append(fi)
        self.inc = defaultdict(list)  # vertex -> list of (edge, eps)
        for e in self.E:
            v, d = e
            self.inc[v].append((e, -1))
            self.inc[add(v, d)].append((e, 1))

    def head(self, e):
        return add(e[0], e[1])

    def partial_matrix(self):
        D = np.zeros((len(self.V), len(self.E)), dtype=np.int64)
        for j, e in enumerate(self.E):
            D[self.vidx[e[0]], j] = -1
            D[self.vidx[self.head(e)], j] = 1
        return D

    def curl_matrix(self):
        C = np.zeros((len(self.F), len(self.E)), dtype=np.int64)
        for fi, cf in enumerate(self.c):
            for e, s in cf.items():
                C[fi, self.eidx[e]] = s
        return C


def add(v, d, s=1):
    w = list(v)
    w[d] += s
    return tuple(w)


def NL_closed_form(L):
    """Exact N_L of Lemma 3.1 by classifying vertices and edges by interior coordinates."""
    if L < 2:
        raise ValueError
    inner = L - 2
    total = 0
    # vertices: each coordinate interior (L-2 choices, contributes 2 faces-dir and 2 edges) or boundary (2 choices)
    for pattern in itertools.product((0, 1), repeat=3):  # 1 = interior
        count = 1
        for p in pattern:
            count *= inner if p else 2
        if count == 0:
            continue
        deg = sum(2 if p else 1 for p in pattern)
        fv = 0
        for a, b in ((0, 1), (0, 2), (1, 2)):
            fv += (2 if pattern[a] else 1) * (2 if pattern[b] else 1)
        total += count * 3 ** (2 * fv + deg - 1)
    for d in range(3):
        others = [x for x in range(3) if x != d]
        for pattern in itertools.product((0, 1), repeat=2):
            count = L - 1
            for p in pattern:
                count *= inner if p else 2
            if count == 0:
                continue
            fe = sum(2 if p else 1 for p in pattern)
            total += count * 3 ** (2 * fe + 1)
    return total


# ----------------------------------------------------------------------------
# group geometry
# ----------------------------------------------------------------------------
def check_geometry():
    g = "geometry"
    for L in (2, 3, 4, 5):
        bx = Box(L)
        D = bx.partial_matrix()
        C = bx.curl_matrix()
        ok = bool(np.all((D @ C.T) % 3 == 0))
        record(g, f"L={L}: face boundaries satisfy partial c^f = 0 (3.1)", ok)
        fe = max(len(bx.Fe[e]) for e in bx.E)
        fv = max(len(bx.Fv[v]) for v in bx.V)
        degs = [len(bx.inc[v]) for v in bx.V]
        ok = fe <= 4 and fv <= 12 and 3 <= min(degs) and max(degs) <= 6
        record(g, f"L={L}: |F(e)|<=4, |F(v)|<=12, 3<=d(v)<=6 (3.2)", ok,
               f"max|F(e)|={fe}, max|F(v)|={fv}, deg range=[{min(degs)},{max(degs)}]")
        direct = sum(3 ** (2 * len(bx.Fe[e]) + 1) for e in bx.E) + \
            sum(3 ** (2 * len(bx.Fv[v]) + len(bx.inc[v]) - 1) for v in bx.V)
        record(g, f"L={L}: closed form for N_L matches direct sum (3.7)", direct == NL_closed_form(L),
               f"N_L = {direct:.6e}" if direct > 1e12 else f"N_L = {direct}")
        ok = L ** 3 <= direct <= (3 ** 10 + 3 ** 29) * L ** 3 and len(bx.E) == 3 * L * L * (L - 1)
        record(g, f"L={L}: L^3 <= N_L <= (3^10+3^29) L^3 and |E| = 3L^2(L-1)", ok)
        rk = rank_mod3(D)
        record(g, f"L={L}: dim K = |E|-|V|+1 (connected box)", len(bx.E) - rk == len(bx.E) - len(bx.V) + 1,
               f"dim K = {len(bx.E) - rk}")
    # configuration count per vertex independent of the charge (L=2 brute force)
    bx = Box(2)
    v = (0, 0, 0)
    deg = len(bx.inc[v])
    for bv in range(3):
        cnt = sum(1 for zs in itertools.product(range(3), repeat=deg)
                  if sum(eps * z for (e, eps), z in zip(bx.inc[v], zs)) % 3 == bv)
        record(g, f"Lemma 3.1: scalar choices at a degree-{deg} vertex with b_v={bv} number 3^(d-1)",
               cnt == 3 ** (deg - 1), f"{cnt}")
    # asymptotics of N_L / L^3
    for L in (10, 100, 1000):
        record(g, f"N_L / L^3 at L={L} lies in [1, 3^10+3^29]", 1 <= NL_closed_form(L) / L ** 3 <= 3 ** 10 + 3 ** 29,
               f"N_L/L^3 = {NL_closed_form(L) / L ** 3:.4e}")


# ----------------------------------------------------------------------------
# full L=2 relational structure
# ----------------------------------------------------------------------------
class Structure:
    """A_b for L=2 built exactly as in Section 3.2."""

    def __init__(self, bx: Box, charge):
        self.bx = bx
        self.b = charge
        # edge atoms
        self.Y = {}  # e -> list of states (u tuple of (r,s) per face in Fe[e] order, z)
        for e in bx.E:
            nf = len(bx.Fe[e])
            states = []
            for uflat in itertools.product(range(3), repeat=2 * nf):
                u = tuple((uflat[2 * i], uflat[2 * i + 1]) for i in range(nf))
                for z in range(3):
                    states.append((u, z))
            self.Y[e] = states
        self.Yindex = {e: {s: i for i, s in enumerate(self.Y[e])} for e in bx.E}
        # configuration atoms: (v, tuple of incident edge states in inc order)
        self.X = {}
        for v in bx.V:
            faces = bx.Fv[v]
            inc = bx.inc[v]
            confs = []
            for eta_flat in itertools.product(range(3), repeat=2 * len(faces)):
                eta = {f: (eta_flat[2 * i], eta_flat[2 * i + 1]) for i, f in enumerate(faces)}
                for zs in itertools.product(range(3), repeat=len(inc) - 1):
                    # last scalar forced
                    partial = sum(eps * z for (e, eps), z in zip(inc[:-1], zs)) % 3
                    eps_last = inc[-1][1]
                    z_last = (eps_last * (charge[v] - partial)) % 3  # eps^{-1} = eps
                    zfull = list(zs) + [z_last]
                    tup = []
                    for (e, eps), z in zip(inc, zfull):
                        u = tuple(eta[f] for f in bx.Fe[e])
                        tup.append((u, z))
                    confs.append(tuple(tup))
            self.X[v] = confs
        self.Xindex = {v: {t: i for i, t in enumerate(self.X[v])} for v in bx.V}

    def size(self):
        return sum(len(s) for s in self.Y.values()) + sum(len(s) for s in self.X.values())

    def zdiff(self, e, s, s2):
        """corrected scalar difference (3.4), relation (3.6)."""
        (u, z), (u2, z2) = s, s2
        corr = sum(self.bx.c[f][e] * omega(u[i], u2[i]) for i, f in enumerate(self.bx.Fe[e]))
        return (z2 - z - HALF * corr) % 3


def h_edge(bx, e, a, k, s):
    """(3.11) for a dict a: face -> vector, k: edge -> scalar."""
    u, z = s
    nu = []
    corr = 0
    for i, f in enumerate(bx.Fe[e]):
        af = a.get(f, (0, 0))
        nu.append(((u[i][0] + af[0]) % 3, (u[i][1] + af[1]) % 3))
        corr += bx.c[f][e] * omega(af, u[i])
    return (tuple(nu), (z + k.get(e, 0) + HALF * corr) % 3)


def h_conf(bx, v, a, k, t):
    return tuple(h_edge(bx, e, a, k, s) for (e, eps), s in zip(bx.inc[v], t))


def group_mul(bx, x, y):
    (a, k), (a2, k2) = x, y
    na = {f: ((a.get(f, (0, 0))[0] + a2.get(f, (0, 0))[0]) % 3, (a.get(f, (0, 0))[1] + a2.get(f, (0, 0))[1]) % 3)
          for f in range(len(bx.F))}
    nk = {}
    for j, e in enumerate(bx.E):
        val = k.get(e, 0) + k2.get(e, 0)
        for f in bx.Fe[e]:
            val += HALF * omega(a.get(f, (0, 0)), a2.get(f, (0, 0))) * bx.c[f][e]
        nk[e] = val % 3
    return na, nk


def random_K_element(bx, rng):
    """random circulation: random combination of face boundaries plus nothing else spans? use kernel basis."""
    D = bx.partial_matrix()
    # sample random vector in kernel by solving: build basis by brute Gaussian elimination
    basis = kernel_basis_mod3(D)
    coeffs = [rng.randrange(3) for _ in basis]
    vec = np.zeros(len(bx.E), dtype=np.int64)
    for c_, bvec in zip(coeffs, basis):
        vec = (vec + c_ * bvec) % 3
    return {e: int(vec[j]) for j, e in enumerate(bx.E)}


_KB_CACHE = {}


def kernel_basis_mod3(M):
    key = (M.shape, M.tobytes())
    if key in _KB_CACHE:
        return _KB_CACHE[key]
    A = np.array(M, dtype=np.int64) % 3
    rows, cols = A.shape
    pivots = []
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c]:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        A[r] = (A[r] * A[r, c]) % 3
        for i in range(rows):
            if i != r and A[i, c]:
                A[i] = (A[i] - A[i, c] * A[r]) % 3
        pivots.append(c)
        r += 1
        if r == rows:
            break
    free = [c for c in range(cols) if c not in pivots]
    basis = []
    for fcol in free:
        vec = np.zeros(cols, dtype=np.int64)
        vec[fcol] = 1
        for i, pc in enumerate(pivots):
            vec[pc] = (-A[i, fcol]) % 3
        basis.append(vec)
    _KB_CACHE[key] = basis
    return basis


def random_H_element(bx, rng, sparse_faces=None):
    faces = range(len(bx.F)) if sparse_faces is None else sparse_faces
    a = {f: (rng.randrange(3), rng.randrange(3)) for f in faces}
    return a, random_K_element(bx, rng)


def check_heisenberg(rng):
    g = "heisenberg"
    bx = Box(2)
    # group axioms and commutator on random elements of H (L=2 and L=3)
    for L in (2, 3):
        B = Box(L)
        ok_assoc = ok_comm = True
        for _ in range(30):
            x, y, z = (random_H_element(B, rng) for _ in range(3))
            lhs = group_mul(B, group_mul(B, x, y), z)
            rhs = group_mul(B, x, group_mul(B, y, z))
            ok_assoc &= lhs == rhs
            # commutator [x,y] = x y x^-1 y^-1
            def inv(w):
                a, k = w
                return ({f: ((-v[0]) % 3, (-v[1]) % 3) for f, v in a.items()}, {e: (-s) % 3 for e, s in k.items()})
            com = group_mul(B, group_mul(B, group_mul(B, x, y), inv(x)), inv(y))
            expect_k = {e: 0 for e in B.E}
            for f, cf in enumerate(B.c):
                w = omega(x[0][f], y[0][f])
                for e, sgn in cf.items():
                    expect_k[e] = (expect_k[e] + w * sgn) % 3
            ok_comm &= all(v == (0, 0) for v in com[0].values()) and com[1] == expect_k
        record(g, f"L={L}: multiplication (3.9) associative on 30 random triples", ok_assoc)
        record(g, f"L={L}: commutator formula (3.10) on 30 random pairs", ok_comm)
        # B(a,a') lies in K
        D = B.partial_matrix()
        okK = True
        for _ in range(10):
            x, y = random_H_element(B, rng), random_H_element(B, rng)
            prod = group_mul(B, x, y)
            vec = np.array([prod[1][e] for e in B.E])
            okK &= bool(np.all((D @ vec) % 3 == 0))
        record(g, f"L={L}: products stay in C_F x K (B(a,a') is a circulation)", okK)

    for name, charge in (("b0", {v: 0 for v in bx.V}), ("b1", {v: (1 if v == (0, 0, 0) else 0) for v in bx.V})):
        S = Structure(bx, charge)
        record(g, f"L=2 {name}: |A_b| equals N_2 from (3.7)", S.size() == NL_closed_form(2), f"|A_b| = {S.size()}")
        for trial in range(3):
            a, k = random_H_element(bx, rng)
            ok = True
            # edges: bijection on each block, Z_delta preserved for all pairs
            for e in bx.E:
                st = S.Y[e]
                img = [h_edge(bx, e, a, k, s) for s in st]
                ok &= len(set(img)) == len(st) and all(t in S.Yindex[e] for t in img)
                n = len(st)
                for i in range(0, n, 7):
                    for j in range(n):
                        ok &= S.zdiff(e, st[i], st[j]) == S.zdiff(e, img[i], img[j])
            # configurations: images are configurations in the same block, Inc preserved by construction of coordinates
            for v in bx.V:
                confs = S.X[v]
                imgs = [h_conf(bx, v, a, k, t) for t in confs]
                ok &= all(t in S.Xindex[v] for t in imgs) and len(set(imgs)) == len(confs)
            record(g, f"L=2 {name}: random h_(a,k) #{trial + 1} is an automorphism (block bijections, images are configurations, Z_delta on every 7th row of pairs; Prop 3.3)", ok)
        # negative control: drop the 1/2 omega correction in (3.11); the Z_delta relations must then break
        a, k = random_H_element(bx, rng)
        broken = False
        for e in bx.E:
            st = S.Y[e]
            img = [(h_edge(bx, e, a, k, s0)[0], (s0[1] + k.get(e, 0)) % 3) for s0 in st]
            for i in range(0, len(st), 11):
                for j in range(len(st)):
                    if S.zdiff(e, st[i], st[j]) != S.zdiff(e, img[i], img[j]):
                        broken = True
                        break
                if broken:
                    break
            if broken:
                break
        record(g, f"L=2 {name}: control: removing the correction term in (3.11) breaks some Z_delta (test is sensitive)", broken)
        # homomorphism: h_x h_y = h_{xy} on all edge atoms
        x, y = random_H_element(bx, rng), random_H_element(bx, rng)
        xy = group_mul(bx, x, y)
        ok = all(h_edge(bx, e, *x, h_edge(bx, e, *y, s)) == h_edge(bx, e, *xy, s) for e in bx.E for s in S.Y[e])
        record(g, f"L=2 {name}: h_x o h_y = h_(xy) on all edge atoms", ok)
        # faithfulness: a nonzero element moves the zero state somewhere
        ok = True
        for _ in range(20):
            a, k = random_H_element(bx, rng)
            nontriv = any(vv != (0, 0) for vv in a.values()) or any(k.values())
            zero_states = [S.Y[e][0] for e in bx.E]
            moved = any(h_edge(bx, e, a, k, zs) != zs for e, zs in zip(bx.E, zero_states))
            ok &= (moved == nontriv)
        record(g, f"L=2 {name}: action is faithful (nontrivial elements move a zero state)", ok)


# ----------------------------------------------------------------------------
# The sentence of Section 4, evaluated relationally on L=2
# ----------------------------------------------------------------------------
def block_graph_distances(nV, adj):
    dist = np.full((nV, nV), -1, dtype=np.int64)
    for s in range(nV):
        dist[s, s] = 0
        dq = deque([s])
        while dq:
            x = dq.popleft()
            for y in adj[x]:
                if dist[s, y] < 0:
                    dist[s, y] = dist[s, x] + 1
                    dq.append(y)
    return dist


def check_sentence(rng, n_alpha=6):
    g = "sentence"
    bx = Box(2)
    for name, charge, expect in (("b0", {v: 0 for v in bx.V}, True),
                                 ("b1", {v: (1 if v == (0, 0, 0) else 0) for v in bx.V}, False)):
        S = Structure(bx, charge)
        # --- relational block structure: recover incidences only through Inc
        inc_pairs = defaultdict(set)  # (v,e) -> set of (conf index, edge state index)
        for v in bx.V:
            for ti, t in enumerate(S.X[v]):
                for (e, eps), s in zip(bx.inc[v], t):
                    inc_pairs[(v, e)].add((ti, S.Yindex[e][s]))
        vlist, elist = bx.V, bx.E
        endpoints = {e: sorted(v for v in vlist if (v, e) in inc_pairs) for e in elist}
        ok = all(len(endpoints[e]) == 2 for e in elist) and \
            len({tuple(x) for x in endpoints.values()}) == len(elist)
        # check (iv): every conf has exactly one Inc neighbour in each incident edge block
        for (v, e), prs in inc_pairs.items():
            cnt = defaultdict(int)
            for ti, si in prs:
                cnt[ti] += 1
            ok &= len(cnt) == len(S.X[v]) and all(c == 1 for c in cnt.values())
        record(g, f"L=2 {name}: Check(A) holds and Inc recovers the box (Lemma 5.1)", ok)
        vi = {v: i for i, v in enumerate(vlist)}
        adj = defaultdict(list)
        for e in elist:
            a_, b_ = endpoints[e]
            adj[vi[a_]].append(vi[b_])
            adj[vi[b_]].append(vi[a_])
        dist = block_graph_distances(len(vlist), adj)
        # resolving 4-tuples
        P = []
        for tup in itertools.product(range(len(vlist)), repeat=4):
            sig = {tuple(int(dist[a, w]) for a in tup) for w in range(len(vlist))}
            if len(sig) == len(vlist):
                P.append(tup)
        paper_tuple = (vi[(0, 0, 0)], vi[(1, 0, 0)], vi[(0, 1, 0)], vi[(0, 0, 1)])
        record(g, f"L=2 {name}: P nonempty and contains (X_o, X_q1, X_q2, X_q3) (Lemma 5.1)",
               len(P) > 0 and paper_tuple in P, f"|P| = {len(P)} of {len(vlist) ** 4}")

        # adjacency tables for match: for vertex v and incident edges e,e' (e!=e'), pairs (s,s') co-occurring
        co = {}  # (v, e1, e2) -> dict s -> set of s2 sharing a configuration at v
        for v in vlist:
            inc = bx.inc[v]
            for i1, (e1, _) in enumerate(inc):
                for i2, (e2, _) in enumerate(inc):
                    if i1 == i2:
                        continue
                    dmap = defaultdict(set)
                    for t in S.X[v]:
                        dmap[S.Yindex[e1][t[i1]]].add(S.Yindex[e2][t[i2]])
                    co[(v, e1, e2)] = dmap

        # face descriptions: every elementary face, every start and direction
        def descriptions():
            for fi, (v0, a, b) in enumerate(bx.F):
                cyc = [v0, add(v0, a), add(add(v0, a), b), add(v0, b)]
                for start in range(4):
                    for direction in (1, -1):
                        vs = [cyc[(start + direction * i) % 4] for i in range(4)]
                        es = []
                        for i in range(4):
                            p, q = vs[i], vs[(i + 1) % 4]
                            e = next(ed for ed in elist if set(endpoints[ed]) == {p, q})
                            es.append(e)
                        yield fi, vs, es

        descs = list(descriptions())
        record(g, f"L=2 {name}: simple 4-cycles described = 8 per elementary face", len(descs) == 8 * len(bx.F),
               f"{len(descs)} descriptions")

        def shared_vertex(vs, i, j):
            return vs[(i + 1) % 4] if j == (i + 1) % 4 else vs[i]

        def adj_test(vs, es, i, s, j, s2):
            return s2 in co[(shared_vertex(vs, i, j), es[i], es[j])][s]

        def match(vs, es, s_pos, s, t_pos, t):
            i, j = s_pos, t_pos
            if j == (i + 1) % 4 or j == (i - 1) % 4:
                return adj_test(vs, es, i, s, j, t)
            k_ = (i + 1) % 4  # j == i or j == i + 2: intervening side e_{i+1}
            qs1 = co[(shared_vertex(vs, i, k_), es[i], es[k_])][s]
            qs2 = co[(shared_vertex(vs, j, k_), es[j], es[k_])][t]
            return not qs1.isdisjoint(qs2)

        # Lemma 5.2 on sampled atom pairs for every description
        ok = True
        for fi, vs, es in descs[::3]:
            for i in range(4):
                for j in range(4):
                    for _ in range(4):
                        s = rng.randrange(len(S.Y[es[i]]))
                        t = rng.randrange(len(S.Y[es[j]]))
                        us = S.Y[es[i]][s][0][bx.Fe[es[i]].index(fi)]
                        ut = S.Y[es[j]][t][0][bx.Fe[es[j]].index(fi)]
                        ok &= match(vs, es, i, s, j, t) == (us == ut)
                    # force an equal pair too
                    s = rng.randrange(len(S.Y[es[i]]))
                    us = S.Y[es[i]][s][0][bx.Fe[es[i]].index(fi)]
                    t = next(t for t in range(len(S.Y[es[j]])) if S.Y[es[j]][t][0][bx.Fe[es[j]].index(fi)] == us)
                    ok &= match(vs, es, i, s, j, t)
        record(g, f"L=2 {name}: match_f(s,s') <=> equal f-vectors on sampled pairs (Lemma 5.2)", ok)

        def base_eq(e, s, t):
            for fi, vs, es in descs:
                if e in es:
                    i = es.index(e)
                    if not match(vs, es, i, s, i, t):
                        return False
            return True

        ok = True
        e0 = elist[0]
        for _ in range(40):
            s, t = rng.randrange(len(S.Y[e0])), rng.randrange(len(S.Y[e0]))
            if rng.random() < 0.5:  # make vectors equal
                t = S.Yindex[e0][(S.Y[e0][s][0], rng.randrange(3))]
            ok &= base_eq(e0, s, t) == (S.Y[e0][s][0] == S.Y[e0][t][0])
        record(g, f"L=2 {name}: baseEq_h(s,s') <=> u = u' (Lemma 5.2)", ok)

        # --- run the guarded selection for several alpha and random paths
        order_ok = True
        trans_ok = True
        cyc_ok = True
        out_ok = True
        pool_func_counts = []
        alphas = [paper_tuple] + rng.sample(P, min(n_alpha - 1, len(P)))
        for alpha in alphas:
            key = lambda w: tuple(int(dist[a, w]) for a in alpha)
            vorder = sorted(range(len(vlist)), key=key)
            rank = {w: r for r, w in enumerate(vorder)}
            def ekey(e):
                a_, b_ = sorted((vi[endpoints[e][0]], vi[endpoints[e][1]]), key=lambda w: rank[w])
                return (rank[a_], rank[b_])
            eorder = sorted(elist, key=ekey)
            root = vorder[0]
            T = set()
            parent = {}
            for w in range(len(vlist)):
                if w == root:
                    continue
                cands = [u for u in adj[w] if dist[root, u] + 1 == dist[root, w]]
                p = min(cands, key=lambda u: rank[u])
                parent[w] = p
                T.add(next(e for e in elist if {vi[x] for x in endpoints[e]} == {w, p}))
            nontree = [e for e in eorder if e not in T]
            order_ok &= len(T) == len(vlist) - 1
            x = {}  # edge -> selected state index
            for e in nontree:
                # candidate set D(alpha,x) by (4.3) using match on every face description containing e
                cand = []
                for s in range(len(S.Y[e])):
                    good = True
                    for fi, vs, es in descs:
                        if e not in es:
                            continue
                        i = es.index(e)
                        for j, e2 in enumerate(es):
                            if e2 in x:
                                if not match(vs, es, i, s, j, x[e2]):
                                    good = False
                                    break
                        if not good:
                            break
                    if good:
                        cand.append(s)
                # (5.3): vectors fixed on faces with a selected edge
                Fx = [f for f in bx.Fe[e] if any(e2 in x for e2 in bx.c[f])]
                vf = {}
                for f in Fx:
                    e2 = next(e2 for e2 in bx.c[f] if e2 in x)
                    vf[f] = S.Y[e2][x[e2]][0][bx.Fe[e2].index(f)]
                expect_c = [s for s in range(len(S.Y[e]))
                            if all(S.Y[e][s][0][bx.Fe[e].index(f)] == vf[f] for f in Fx)]
                order_ok &= cand == expect_c and len(cand) > 0
                # tree return path from V to U and the circulation k
                def tree_path(src, dst):
                    # path in T between vertex indices
                    tadj = defaultdict(list)
                    for te in T:
                        p_, q_ = (vi[w] for w in endpoints[te])
                        tadj[p_].append((q_, te))
                        tadj[q_].append((p_, te))
                    prev = {src: None}
                    dq = deque([src])
                    while dq:
                        a_ = dq.popleft()
                        for b_, te in tadj[a_]:
                            if b_ not in prev:
                                prev[b_] = (a_, te)
                                dq.append(b_)
                    path = []
                    cur = dst
                    while prev[cur] is not None:
                        a_, te = prev[cur]
                        path.append((te, a_, cur))
                        cur = a_
                    return list(reversed(path))
                # witnesses for sampled ordered pairs (all pairs when small)
                pairs = [(s, t) for s in cand for t in cand]
                if len(pairs) > 400:
                    pairs = rng.sample(pairs, 400)
                for (s, t) in pairs:
                    (u, z), (u2, z2) = S.Y[e][s], S.Y[e][t]
                    a = {f: ((u2[i][0] - u[i][0]) % 3, (u2[i][1] - u[i][1]) % 3) for i, f in enumerate(bx.Fe[e])}
                    a = {f: vv for f, vv in a.items() if vv != (0, 0)}
                    # local map l = h_{a,0}: count moved atoms <= B
                    s1 = h_edge(bx, e, a, {}, S.Y[e][s])
                    eta = (z2 - s1[1]) % 3
                    k = {}
                    if eta:
                        tail, headv = vi[e[0]], vi[bx.head(e)]
                        U_, V_ = (tail, headv) if eta == 1 else (headv, tail)
                        cyc = [(e, U_, V_)] + tree_path(V_, U_)
                        for (ce, p_, q_) in cyc:
                            sign = 1 if (vi[ce[0]], vi[bx.head(ce)]) == (p_, q_) else -1
                            k[ce] = sign % 3
                        # relational cycle relation with o = origin: delta from distances
                        o = vi[(0, 0, 0)]
                        for (ce, p_, q_) in cyc:
                            delta = 1 if dist[o, p_] < dist[o, q_] else 2
                            cyc_ok &= delta == k[ce]
                        # spot-check that c_Y pairs exactly states with u'=u and Z_delta, i.e. graph of h_{0,k}
                        ce = cyc[-1][0]
                        si = rng.randrange(len(S.Y[ce]))
                        st = S.Y[ce][si]
                        partners = [s2 for s2 in S.Y[ce] if s2[0] == st[0] and S.zdiff(ce, st, s2) == k[ce]]
                        cyc_ok &= partners == [h_edge(bx, ce, {}, k, st)]
                    # g = h_{0,k} o h_{a,0}: g(s)=t, fixes x pointwise, preserves blocks
                    img = h_edge(bx, e, {}, k, h_edge(bx, e, a, {}, S.Y[e][s]))
                    trans_ok &= img == S.Y[e][t]
                    for e2, si in x.items():
                        st = S.Y[e2][si]
                        trans_ok &= h_edge(bx, e2, {}, k, h_edge(bx, e2, a, {}, st)) == st
                    trans_ok &= all(ce not in x for ce in k)
                # moved atoms of the local map for the largest a seen (first parameter only)
                nmoved = 0
                if alpha != paper_tuple:
                    x[e] = rng.choice(cand)
                    continue
                a_full = {f: (1, 0) for f in bx.Fe[e] if f not in Fx}
                for e2 in bx.E:
                    nmoved += sum(1 for st in S.Y[e2] if h_edge(bx, e2, a_full, {}, st) != st)
                for v in bx.V:
                    if any(f in a_full for f in bx.Fv[v]):
                        nmoved += sum(1 for t in S.X[v] if h_conf(bx, v, a_full, {}, t) != t)
                pool_func_counts.append(nmoved)
                trans_ok &= nmoved <= 16 * (3 ** 9 + 3 ** 29)
                x[e] = rng.choice(cand)
            # output test: allowed configurations then deletion along tree edges
            Xsets = {}
            for v in vlist:
                allowed = []
                for ti, t in enumerate(S.X[v]):
                    okv = True
                    for (e, eps), st in zip(bx.inc[v], t):
                        if e not in T and S.Yindex[e][st] != x[e]:
                            okv = False
                            break
                    if okv:
                        allowed.append(ti)
                Xsets[v] = set(allowed)
            changed = True
            while changed:
                changed = False
                for te in T:
                    p_, q_ = endpoints[te]
                    for (v, w) in ((p_, q_), (q_, p_)):
                        iv = [i for i, (ee, _) in enumerate(bx.inc[v]) if ee == te][0]
                        iw = [i for i, (ee, _) in enumerate(bx.inc[w]) if ee == te][0]
                        support = {S.X[w][ti][iw] for ti in Xsets[w]}
                        keep = {ti for ti in Xsets[v] if S.X[v][ti][iv] in support}
                        if keep != Xsets[v]:
                            Xsets[v] = keep
                            changed = True
            out = all(len(Xsets[v]) > 0 for v in vlist)
            out_ok &= (out == expect)
        record(g, f"L=2 {name}: parent tree spans, candidate sets equal (5.3) and are nonempty", order_ok,
               f"{len(alphas)} parameter tuples")
        record(g, f"L=2 {name}: origin labels 1,2 give the traversal signs; cycle relation = graph of h_(0,k) (Prop 5.3)", cyc_ok)
        record(g, f"L=2 {name}: g = h_(0,k) o h_(a,0) maps s to s', fixes x pointwise, local part moves <= B atoms (Prop 5.3)",
               trans_ok, f"max atoms moved by a local map = {max(pool_func_counts)}, B = {16 * (3 ** 9 + 3 ** 29)}")
        record(g, f"L=2 {name}: tree-elimination output = {expect} on every tested parameter and path (Lemma 4.1, Thm 5.5)", out_ok)


# ----------------------------------------------------------------------------
# coordinate-level checks for larger boxes
# ----------------------------------------------------------------------------
def random_spanning_tree(bx, rng):
    n = len(bx.V)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    edges = bx.E[:]
    rng.shuffle(edges)
    T = []
    for e in edges:
        a, b = find(bx.vidx[e[0]]), find(bx.vidx[bx.head(e)])
        if a != b:
            parent[a] = b
            T.append(e)
    return T


def check_linear(rng):
    g = "linear"
    for L in (3, 4, 5, 6):
        bx = Box(L)
        D = bx.partial_matrix()
        ok = True
        for _ in range(6):
            T = set(random_spanning_tree(bx, rng))
            nontree = [j for j, e in enumerate(bx.E) if e not in T]
            tree = [j for j, e in enumerate(bx.E) if e in T]
            z = np.zeros(len(bx.E), dtype=np.int64)
            for j in nontree:
                z[j] = rng.randrange(3)
            for bname, bvec in (("b0", np.zeros(len(bx.V), dtype=np.int64)),
                                ("b1", np.eye(len(bx.V), dtype=np.int64)[0])):
                r = (bvec - D[:, nontree] @ z[nontree]) % 3
                solv = solvable_mod3(D[:, tree], r)
                ok &= solv == (bname == "b0")
                if bname == "b0":
                    ok &= rank_mod3(D[:, tree]) == len(tree)  # uniqueness (Lemma 5.4)
        record(g, f"L={L}: any non-tree scalar selection extends for b0 and never for b1 (Thm 5.5, scalar part)", ok)
    # Lemma 5.4 on random labelled trees
    ok = True
    for n in range(1, 30):
        Tadj = [(i, rng.randrange(i)) for i in range(1, n)]
        M = np.zeros((n, len(Tadj)), dtype=np.int64)
        for j, (a, b) in enumerate(Tadj):
            s = rng.choice((1, -1))
            M[a, j], M[b, j] = s, -s
        r = np.array([rng.randrange(3) for _ in range(n)])
        r[-1] = (-(r[:-1].sum())) % 3
        ok &= solvable_mod3(M, r) and rank_mod3(M) == len(Tadj)
    record(g, "Lemma 5.4: zero-sum divergence on a tree has exactly one solution (n = 1..29)", ok)
    # Lemma 7.4 partial-flow extension criterion
    for L in (3, 4):
        bx = Box(L)
        D = bx.partial_matrix()
        ok = True
        bound_ok = True
        c = 1 - 2 ** (-1 / 3)
        for _ in range(80):
            tsize = rng.randrange(1, 4 * L)
            Tset = set(rng.sample(bx.E, tsize))
            sigma = {e: rng.randrange(3) for e in Tset}
            Tidx = [bx.eidx[e] for e in Tset]
            rest = [j for j in range(len(bx.E)) if j not in Tidx]
            rhs = (-D[:, Tidx] @ np.array([sigma[bx.E[j]] for j in Tidx])) % 3
            ext = solvable_mod3(D[:, rest], rhs)
            # components of G \ T
            adjl = defaultdict(list)
            for j in rest:
                a, b = bx.vidx[bx.E[j][0]], bx.vidx[bx.head(bx.E[j])]
                adjl[a].append(b)
                adjl[b].append(a)
            seen = [-1] * len(bx.V)
            comps = []
            for s0 in range(len(bx.V)):
                if seen[s0] >= 0:
                    continue
                comp = [s0]
                seen[s0] = len(comps)
                dq = deque([s0])
                while dq:
                    x = dq.popleft()
                    for y in adjl[x]:
                        if seen[y] < 0:
                            seen[y] = len(comps)
                            comp.append(y)
                            dq.append(y)
                comps.append(comp)
            balanced = True
            for comp in comps:
                R = 0
                for vv in comp:
                    for (e, eps) in bx.inc[bx.V[vv]]:
                        if e in Tset:
                            R += eps * sigma[e]
                if R % 3:
                    balanced = False
            if not balanced:
                small = [comp for comp in comps if sum(eps * sigma[e] for vv in comp for (e, eps) in bx.inc[bx.V[vv]] if e in Tset) % 3
                         and len(comp) <= L ** 3 / 2 and len(comp) <= (tsize / c) ** 1.5]
                bound_ok &= len(small) > 0
            ok &= ext == balanced
        record(g, f"L={L}: extension exists <=> every component balanced (Lemma 7.4), 80 random (T, sigma)", ok)
        record(g, f"L={L}: a violating component of size <= min(L^3/2, (|T|/c)^1.5) exists when unbalanced (Lemma 7.4)", bound_ok)


# ----------------------------------------------------------------------------
# support: Lemma 6.2 and the rank claim of Prop 6.3
# ----------------------------------------------------------------------------
def sparse_representative(bx, ell):
    """The three-stage construction in the proof of Lemma 6.2. ell: dict edge -> F3. returns r, i0."""
    L = bx.L
    def get(r, v, d):
        return r.get((v, d), 0)
    curl = {}
    for fi, cf in enumerate(bx.c):
        curl[fi] = sum(s * ell.get(e, 0) for e, s in cf.items()) % 3
    # stage 1
    phi1 = {}
    for v in bx.V:
        i, j, k = v
        phi1[v] = sum(ell.get(((u, j, k), 0), 0) for u in range(i)) % 3
    def sub_grad(r, phi):
        out = {}
        for e in bx.E:
            out[e] = (r.get(e, 0) - (phi[bx.head(e)] - phi[e[0]])) % 3
        return out
    r1 = sub_grad(ell, phi1)
    # choose slice i0 with fewest nonzero 23 curls
    t23 = defaultdict(int)
    for fi, (v, a, b) in enumerate(bx.F):
        if (a, b) == (1, 2) and curl[fi]:
            t23[v[0]] += 1
    i0 = min(range(L), key=lambda i: t23[i])
    phi2 = {}
    for v in bx.V:
        i, j, k = v
        phi2[v] = sum(r1.get(((i0, w, k), 1), 0) for w in range(j)) % 3
    r2 = sub_grad(r1, phi2)
    phi3 = {}
    for v in bx.V:
        i, j, k = v
        phi3[v] = sum(r2.get(((i0, 0, w), 2), 0) for w in range(k)) % 3
    r = sub_grad(r2, phi3)
    return r, curl


def check_support(rng):
    g = "support"
    for L in (2, 3, 4, 5, 6, 7):
        bx = Box(L)
        D = bx.partial_matrix()
        Cm = bx.curl_matrix()
        ok_curl = ok_bound = ok_grad = True
        worst = 0.0
        for trial in range(25):
            # gradient + sparse perturbation gives few nonzero curls; also some dense cases
            phi = {v: rng.randrange(3) for v in bx.V}
            ell = {e: (phi[bx.head(e)] - phi[e[0]]) % 3 for e in bx.E}
            nper = rng.choice([0, 1, 2, 3, L, 2 * L]) if trial < 20 else len(bx.E)
            for e in rng.sample(bx.E, min(nper, len(bx.E))):
                ell[e] = (ell[e] + rng.randrange(1, 3)) % 3
            r, curl = sparse_representative(bx, ell)
            t = sum(1 for v in curl.values() if v)
            lv = np.array([ell[e] for e in bx.E])
            rv = np.array([r[e] for e in bx.E])
            ok_curl &= bool(np.all((Cm @ (lv - rv)) % 3 == 0))
            # l - r is a gradient: in the image of partial^T
            ok_grad &= solvable_mod3(D.T, (lv - rv) % 3)
            supp = int(np.count_nonzero(rv))
            ok_bound &= supp <= L * t and supp <= 2 * L * t
            if t:
                worst = max(worst, supp / (L * t))
            if t == 0:
                ok_bound &= supp == 0
        record(g, f"L={L}: Lemma 6.2 construction keeps the curl and differs by a gradient", ok_curl and ok_grad)
        record(g, f"L={L}: Lemma 6.2 support bound |supp r| <= L t (stated: <= 2 L t)", ok_bound,
               f"max |supp r|/(L t) = {worst:.3f}")
    # rank of beta_ell = 2 t (Prop 6.3)
    for L in (2, 3):
        bx = Box(L)
        nF = len(bx.F)
        ok = True
        for _ in range(15):
            coef = [rng.randrange(3) if rng.random() < 0.4 else 0 for _ in range(nF)]
            Mb = np.zeros((2 * nF, 2 * nF), dtype=np.int64)
            for f, cf in enumerate(coef):
                # omega((r,s),(r',s')) = r s' - s r'
                Mb[2 * f, 2 * f + 1] = cf
                Mb[2 * f + 1, 2 * f] = -cf
            t = sum(1 for cf in coef if cf)
            ok &= rank_mod3(Mb) == 2 * t
        record(g, f"L={L}: rank of beta_ell equals 2 x (number of nonzero curls) (Prop 6.3)", ok)
        # dim K^perp = rank partial = dim im partial^T and curl of im partial^T is 0
        D = bx.partial_matrix()
        Cm = bx.curl_matrix()
        ok = bool(np.all((Cm @ D.T) % 3 == 0))
        record(g, f"L={L}: gradients have zero curl (C partial^T = 0)", ok)
        # zero-curl cochains are gradients: rank(C) + rank(partial) = |E| on the simply connected box
        record(g, f"L={L}: ker(curl) = im(partial^T) (rank C + rank partial = |E|)",
               rank_mod3(Cm) + rank_mod3(D) == len(bx.E), f"{rank_mod3(Cm)} + {rank_mod3(D)} = {len(bx.E)}")


# ----------------------------------------------------------------------------
# boundary: Lemma 7.1
# ----------------------------------------------------------------------------
def edge_boundary(bx, Rset):
    cnt = 0
    for e in bx.E:
        a, b = e[0] in Rset, bx.head(e) in Rset
        cnt += a != b
    return cnt


def check_boundary(rng):
    g = "boundary"
    c = 1 - 2 ** (-1 / 3)
    bx = Box(2)
    worst = 1e9
    ok = True
    for mask in range(1, 256):
        R = {bx.V[i] for i in range(8) if mask >> i & 1}
        if len(R) > 4:
            continue
        val = edge_boundary(bx, R) / len(R) ** (2 / 3)
        worst = min(worst, val)
        ok &= val >= c - 1e-12
    record(g, "L=2: |boundary R| >= c |R|^(2/3) for every R with |R| <= 4 (exhaustive)", ok,
           f"min ratio {worst:.4f} vs c = {c:.4f}")
    for L in (3, 4):
        bx = Box(L)
        worst = 1e9
        ok = True
        samples = []
        for _ in range(4000):
            size = rng.randrange(1, L ** 3 // 2 + 1)
            samples.append(set(rng.sample(bx.V, size)))
        for x1 in range(L):
            for y1 in range(L):
                for z1 in range(L):
                    R = {v for v in bx.V if v[0] <= x1 and v[1] <= y1 and v[2] <= z1}
                    if 0 < len(R) <= L ** 3 / 2:
                        samples.append(R)
        for x0 in range(3 * L):
            R = {v for v in bx.V if sum(v) <= x0}
            if 0 < len(R) <= L ** 3 / 2:
                samples.append(R)
        for R in samples:
            val = edge_boundary(bx, R) / len(R) ** (2 / 3)
            worst = min(worst, val)
            ok &= val >= c - 1e-12
        record(g, f"L={L}: boundary estimate on {len(samples)} sampled and box-shaped sets (Lemma 7.1)", ok,
               f"min ratio {worst:.4f} vs c = {c:.4f}")


# ----------------------------------------------------------------------------
# constants
# ----------------------------------------------------------------------------
def check_constants():
    g = "constants"
    B = 16 * (3 ** 9 + 3 ** 29)
    record(g, "B = 16(3^9 + 3^29)", B == 1098086038153056, f"B = {B} ~ {B:.3e}")
    record(g, "max |Y_e| = 3^9 and max |X_v| = 3^29 (interior edge, interior vertex)",
           3 ** (2 * 4 + 1) == 3 ** 9 and 3 ** (2 * 12 + 6 - 1) == 3 ** 29)
    c = 1 - 2 ** (-1 / 3)
    # Lemma 7.2: smallest L with c^{-3/2} (12 M)^{3/2} < L^3, M = floor(L^{7/4})
    def giant_ok(L):
        M = math.floor(L ** 1.75)
        return c ** -1.5 * (12 * M) ** 1.5 < L ** 3
    lo, hi = 2, 2
    while not giant_ok(hi):
        hi *= 2
    while lo < hi:
        mid = (lo + hi) // 2
        if giant_ok(mid):
            hi = mid
        else:
            lo = mid + 1
    record(g, "Lemma 7.2: first L where the counting bound in its proof rules out all-small components",
           giant_ok(lo) and not giant_ok(lo - 1), f"L >= {lo:,} (about {lo:.2e}); check monotone beyond")
    # Corollary 7.6 threshold for sample (q, m), in log scale
    rows = []
    for q, m in ((1, 10), (2, 50), (4, 200)):
        def cond(L):
            N = NL_closed_form(L) if L < 10 ** 6 else None
            logN = math.log(N, 3) if N else math.log(NL_closed_form(10 ** 3) / 10 ** 9, 3) + 3 * math.log(L, 3)
            s = math.ceil(2 * L * (q * logN + 1) ** 2) + 1
            M = math.floor(L ** 1.75)
            r = (m + 4) * s
            return 7 * r + 7 * (6 * r / c) ** 1.5 + 1 <= M and max(4, m + 1) * s <= M and giant_ok(L)
        L = 2
        while not cond(L):
            L = int(L * 1.5) + 1
            if L > 10 ** 80:
                break
        lo_, hi_ = max(2, int(L / 1.5) - 1), L
        while lo_ < hi_:
            mid = (lo_ + hi_) // 2
            if cond(mid):
                hi_ = mid
            else:
                lo_ = mid + 1
        rows.append((q, m, lo_))
        record(g, f"Corollary 7.6 sufficient L for q={q}, m={m} (first L where all stated inequalities hold)",
               cond(lo_), f"L >= {lo_:.3e}")
    return rows


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", default="", help="comma list of groups")
    ap.add_argument("--json", default="", help="write results JSON here")
    ap.add_argument("--seed", type=int, default=20261210)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    groups = {
        "geometry": lambda: check_geometry(),
        "heisenberg": lambda: check_heisenberg(rng),
        "sentence": lambda: check_sentence(rng),
        "linear": lambda: check_linear(rng),
        "support": lambda: check_support(rng),
        "boundary": lambda: check_boundary(rng),
        "constants": lambda: check_constants(),
    }
    sel = [s for s in args.only.split(",") if s] or list(groups)
    t0 = time.time()
    for s in sel:
        groups[s]()
    dt = time.time() - t0
    summary = {"checks": len(RESULTS), "passed": sum(r["passed"] for r in RESULTS),
               "failed": sum(not r["passed"] for r in RESULTS), "seconds": round(dt, 1),
               "seed": args.seed, "python": platform.python_version(), "numpy": np.__version__}
    print(json.dumps(summary))
    if args.json:
        with open(args.json, "w") as fh:
            json.dump({"summary": summary, "results": RESULTS}, fh, indent=1)
    sys.exit(0 if summary["failed"] == 0 else 1)


if __name__ == "__main__":
    main()
