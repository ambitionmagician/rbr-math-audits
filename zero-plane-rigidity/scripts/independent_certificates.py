#!/usr/bin/env python3
"""
independent_certificates.py
Radical Blueprinting Research (RBR) audit tooling.

Independent re-derivation of the finite, checkable claims in the OpenAI Math
Release preprint "Zero-Plane Rigidity for Einstein Four-Manifolds"
(October 4, 2026).

This script does NOT import or reuse the authors' verification package
(verify.py / polynomial.py / results.json). Every polynomial below is rebuilt
from the formulas as printed in the manuscript, using SymPy rational
arithmetic. Triangle Bernstein coefficients are computed by homogenization
(a different route from the closed-form coefficient sum printed in
Lemma A.1), so agreement is a genuine cross-check of the printed tables.

Scope: finite arithmetic and polynomial identities only. Passing these checks
does not verify the geometric or analytic arguments of the paper.

Usage:
    python independent_certificates.py            # run everything
    python independent_certificates.py --json out.json
    python independent_certificates.py --only volume,moment

Exit status 0 means every check passed.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from fractions import Fraction

import sympy as sp

R = sp.Rational
x, z, w, u, v, b, t, n = sp.symbols("x z w u v b t n", real=True)

RESULTS: list[dict] = []


def record(group: str, name: str, passed: bool, detail: str = "") -> None:
    RESULTS.append({"group": group, "check": name, "passed": bool(passed), "detail": detail})
    flag = "PASS" if passed else "FAIL"
    print(f"[{flag}] {group}: {name}" + (f"  ({detail})" if detail else ""))


def frac_str(q) -> str:
    q = sp.Rational(q)
    return f"{q.p}/{q.q}" if q.q != 1 else str(q.p)


# ---------------------------------------------------------------------------
# Bernstein machinery (independent implementation)
# ---------------------------------------------------------------------------

def bernstein_interval(expr, var, r, s, N=None):
    """Degree-N Bernstein coefficients of expr(var) on [r, s].

    Computed by substituting var = r + (s - r) y, then expanding
    y^j = y^j (y + (1 - y))^(N - j) and reading off coefficients of
    binom(N, i) y^i (1 - y)^(N - i). Exact rationals.
    """
    y = sp.Symbol("y")
    p = sp.Poly(sp.expand(expr.subs(var, r + (s - r) * y)), y)
    deg = p.degree()
    if N is None:
        N = deg
    if deg > N:
        raise ValueError(f"degree {deg} exceeds N={N}")
    a = [p.coeff_monomial(y ** j) for j in range(N + 1)]
    h = []
    for i in range(N + 1):
        acc = sp.Integer(0)
        for j in range(i + 1):
            acc += a[j] * sp.binomial(i, j) / sp.binomial(N, j)
        h.append(sp.Rational(acc))
    return h, deg


def bernstein_triangle(expr, verts, N):
    """Normalized degree-N triangular Bernstein coefficients of expr(v, b).

    Homogenization route: (v, b) = u1 p1 + u2 p2 + u3 p3 with u1+u2+u3 = 1;
    multiply each monomial of total degree d by (u1+u2+u3)^(N-d) and divide the
    coefficient of u1^i u2^j u3^k by the multinomial N!/(i! j! k!).
    Returns dict {(i, j): coeff} and the polynomial's degree.
    """
    u1, u2, u3 = sp.symbols("u1 u2 u3")
    (r1, s1), (r2, s2), (r3, s3) = verts
    V = r1 * u1 + r2 * u2 + r3 * u3
    W = s1 * u1 + s2 * u2 + s3 * u3
    P = sp.Poly(sp.expand(expr), v, b)
    deg = P.total_degree()
    if deg > N:
        raise ValueError(f"degree {deg} exceeds N={N}")
    S = u1 + u2 + u3
    total = sp.Integer(0)
    for (dv, db), c in P.terms():
        d = dv + db
        total += c * V ** dv * W ** db * S ** (N - d)
    H = sp.Poly(sp.expand(total), u1, u2, u3)
    out = {}
    for i in range(N + 1):
        for j in range(N + 1 - i):
            k = N - i - j
            c = H.coeff_monomial(u1 ** i * u2 ** j * u3 ** k)
            mult = sp.factorial(N) / (sp.factorial(i) * sp.factorial(j) * sp.factorial(k))
            out[(i, j)] = sp.Rational(c) / mult
    return out, deg


# ---------------------------------------------------------------------------
# Paper constants and functions (Section 6, as printed)
# ---------------------------------------------------------------------------
D_CONST = R(158)
h_CONST = R(17, 10)
ZS = [R(q, 4) for q in (-43, -45, -63, 21, 183, 208, 61, 46, 101, 79, -41)]


def kappa_expr(V, W):
    a_ = V - 1
    s_ = W - 1
    z1, z2 = ZS[0], ZS[1]
    k = (-D_CONST / 6 * (a_ - s_) + z1 * a_ ** 2
         + (60 - 2 * D_CONST / 9 + 2 * z1) * a_ * s_ + z2 * s_ ** 2)
    for i in range(4):
        k += ZS[2 + i] * a_ ** i * s_ ** (3 - i)
    for i in range(5):
        k += ZS[6 + i] * a_ ** i * s_ ** (4 - i)
    return sp.expand(k)


p1, p2 = sp.symbols("p1 p2")
KAPPA_GENERIC = kappa_expr(p1, p2)
DK1 = sp.diff(KAPPA_GENERIC, p1)
DK2 = sp.diff(KAPPA_GENERIC, p2)


def kap(V, W):
    return sp.expand(KAPPA_GENERIC.subs({p1: V, p2: W}, simultaneous=True))


def d1kap(V, W):
    return sp.expand(DK1.subs({p1: V, p2: W}, simultaneous=True))


def d2kap(V, W):
    return sp.expand(DK2.subs({p1: V, p2: W}, simultaneous=True))


def theta_expr(V, W):
    nn = (2 - V - W) / 2
    tt = (V - W) / 2
    return sp.expand((nn ** 2 * (1 - nn) * (105 + 5 * nn) + tt ** 2 * (4 + 360 * nn - 586 * nn ** 2) - 4 * tt ** 4) / 4)


def c_expr(V, W):
    return R(2, 5) - R(3, 10) * V * W


def m_expr(V, W):
    return sp.expand((1 - R(3, 8) * (V - W)) ** 2)


def X_expr(V, W):
    a_, s_ = V - 1, W - 1
    d0 = 2 - V - W
    return sp.expand(m_expr(V, W) * (-70 + 100 * V - 25 * V ** 2 - 5 * W ** 2)
                     + R(5, 3) * h_CONST * (6 * (a_ ** 2 + s_ ** 2) + 32 * a_ * d0))


# ---------------------------------------------------------------------------
# Check groups
# ---------------------------------------------------------------------------

def check_topology():
    g = "integer case (Prop 4.8)"
    allowed = []
    for chi in range(2, 7):
        npm = chi - 2
        for nplus in range(npm + 1):
            nminus = npm - nplus
            tau = nplus - nminus
            if tau != 0 and Fraction(abs(tau), chi) < Fraction(4, 15):
                allowed.append((chi, tau))
    record(g, "only (chi,|tau|)=(5,1) survives chi<7, |tau|/chi<4/15, parity",
           sorted({(c, abs(tt)) for c, tt in allowed}) == [(5, 1)], f"survivors={allowed}")
    s0 = sp.Symbol("s0")
    poly = 2 * (1 - R(3, 40) * s0) * (1 + s0)
    record(g, "2(1-3s/40)(1+s) increasing on [2,4], equals 7 at s=4",
           poly.subs(s0, 4) == 7 and all(sp.diff(poly, s0).subs(s0, q) > 0 for q in (2, 3, 4)))
    ratio = R(2, 3) * (s0 - 2) / (1 + s0)
    record(g, "(2/3)(s0-2)/(1+s0) = 4/15 at s0=4", ratio.subs(s0, 4) == R(4, 15))
    P = sp.Symbol("P")
    Ev2 = sp.Symbol("Ev2")
    sol = sp.solve(sp.Eq(R(1, 5), R(2, 3) * (Ev2 - P) / (1 + Ev2 + P)), Ev2)[0]
    record(g, "E v^2 = (13P+3)/7 when chi=5, tau=1", sp.simplify(sol - (13 * P + 3) / 7) == 0)
    Eb = sp.Symbol("Eb")
    ineq = sp.expand(7 * (4 - 4 * Eb + P) - (13 * P + 3))
    record(g, "(13P+3)/7 <= 4 - 4E b + P  <=>  28 E b + 6P <= 25",
           sp.expand(ineq - (25 - 28 * Eb - 6 * P)) == 0)
    record(g, "mass 9/32 at 2: constraint expectations -5/2 and -1/8",
           R(9, 32) * (28 * 2 + 6 * 4) - 25 == R(-5, 2) and 1 - R(9, 32) * 4 == R(-1, 8))


def check_model_spaces():
    g = "model spaces vs (6),(7)"
    pi2 = sp.pi ** 2
    cases = {
        "round S^4 (Ric=3g)": dict(V=8 * pi2 / 3, Ev2=0, Eb2=0, chi=2, tau=0),
        "CP^2 Fubini-Study (Ric=3g)": dict(V=2 * pi2, Ev2=1, Eb2=0, chi=3, tau=1),
        "S^2(1/sqrt3) x S^2(1/sqrt3)": dict(V=(4 * sp.pi / 3) ** 2, Ev2=1, Eb2=1, chi=4, tau=0),
    }
    for name, c in cases.items():
        e_ok = sp.simplify(8 * pi2 * c["chi"] - 6 * c["V"] * (1 + c["Ev2"] + c["Eb2"])) == 0
        s_ok = sp.simplify(12 * pi2 * c["tau"] - 6 * c["V"] * (c["Ev2"] - c["Eb2"])) == 0
        record(g, f"{name}: Euler and signature identities (6)", e_ok and s_ok)
        s0 = c["Ev2"] + c["Eb2"]
        lhs = sp.nsimplify(c["V"] / (8 * pi2 / 3))
        rhs = 1 - R(3, 40) * s0
        record(g, f"{name}: volume deficit (7) holds", lhs <= rhs, f"V/(8pi^2/3)={lhs}, bound={rhs}")


def check_volume():
    g = "volume deficit (Sec 4)"
    a0, b0 = R(157, 50), R(22, 7)
    record(g, "157/50 < pi < 22/7", a0 < sp.pi and sp.pi < b0)
    S = a0 * z - (b0 * z) ** 3 / 6 + (a0 * z) ** 5 / 120 - (b0 * z) ** 7 / 5040
    printed = (R(157, 50) * z - R(5324, 1029) * z ** 3 + R(95388992557, 37500000000) * z ** 5
               - R(155897368, 259416045) * z ** 7)
    record(g, "sine minorant S(z) expanded coefficients match Lemma 4.6", sp.expand(S - printed) == 0)
    lin = a0 - b0 ** 3 / 24 - b0 ** 7 / 322560
    record(g, "a0 - b0^3/24 - b0^7/322560 >= 9/5", lin >= R(9, 5), f"value={frac_str(lin)}")
    # float sanity sample of S <= sin(pi z) on [0,1/2] (labelled as non-exact)
    worst = min(math.sin(math.pi * k / 2000) - float(S.subs(z, R(k, 2000))) for k in range(1001))
    record(g, "[float sample] 0 <= sin(pi z) - S(z) on [0,1/2], 1001 points", worst >= -1e-15,
           f"min gap={worst:.3e}")
    # f, the comparison function, and prefactor
    beta = u ** 2 / (1 - u ** 2)
    diff = sp.factor(sp.together((3 - 4 * u ** 2) - (3 + 5 * u ** 2 + 6 * u ** 4) * (1 - u ** 2) ** 3))
    target = sp.factor(u ** 6 * (6 - 13 * u ** 2 + 6 * u ** 4))
    record(g, "f <= beta^2(3-beta) on [0,5/8] reduces to u^6(6-13u^2+6u^4) >= 0",
           sp.simplify(diff - target) == 0, f"difference factors as {diff}")
    q = 6 - 13 * u ** 2 + 6 * u ** 4
    record(g, "6-13u^2+6u^4 > 0 on [0,5/8] (roots at u^2=2/3,3/2)",
           sp.solve(q, u) and all(abs(float(r)) > 5 / 8 for r in sp.solve(q, u)))
    f58 = (u ** 4 * (3 + 5 * u ** 2 + 6 * u ** 4)).subs(u, R(5, 8))
    record(g, "f(5/8) = 7511875/8388608", f58 == R(7511875, 8388608))
    bt = beta.subs(u, R(5, 8))
    cmp58 = sp.Min(1, bt ** 2 * sp.Max(1, 3 - bt))
    record(g, "comparison function at 5/8 equals 57500/59319 > 15/16",
           sp.nsimplify(cmp58) == R(57500, 59319) and R(57500, 59319) > R(15, 16))
    tt = sp.Symbol("tt", positive=True)
    s_ = sp.Symbol("s_", positive=True)
    wgt = 2 / tt * sp.sin(sp.pi * s_ / tt) ** 2
    m1 = sp.integrate(s_ * wgt, (s_, 0, tt))
    m2 = sp.integrate(s_ ** 2 * wgt, (s_, 0, tt))
    var = sp.simplify(m2 - m1 ** 2)
    record(g, "sine-squared weight has time variance t^2(1/12 - 1/(2 pi^2))",
           sp.simplify(var - tt ** 2 * (R(1, 12) - 1 / (2 * sp.pi ** 2))) == 0)
    record(g, "(3/2) pi^2 (1/12 - 1/(2pi^2)) <= 1/2  (so factor >= 1 - u^2/2)",
           sp.pi ** 2 / 8 - R(3, 4) <= R(1, 2))
    # prefactor: (2 pi^2)(1/6)(3/2) / (8 pi^2/3) * pi = 9 pi / 48
    pref = 2 * sp.pi ** 2 * R(1, 6) * R(3, 2) / (8 * sp.pi ** 2 / 3) * sp.pi
    record(g, "eta_+ prefactor equals 9 pi/48", sp.simplify(pref - 9 * sp.pi / 48) == 0)
    # determinant loss identity for trace-free B
    B = sp.Matrix(3, 3, sp.symbols("B0:9"))
    B = (B + B.T) / 2
    B[2, 2] = -B[0, 0] - B[1, 1]
    be = sp.Symbol("be")
    loss = sp.expand(1 - (sp.eye(3) - be * B).det())
    hs = sum(B[i, j] ** 2 for i in range(3) for j in range(3))
    record(g, "1 - det(I - beta B) = beta^2 |B|^2/2 + beta^3 det B (tr B = 0)",
           sp.expand(loss - (be ** 2 * hs / 2 + be ** 3 * B.det())) == 0)
    # exact integrals of the three rows
    f_low = u ** 4 * (3 + 5 * u ** 2 + 6 * u ** 4)
    pref_row = 9 * a0 / 48
    rows = [
        ("[0,1/2]", f_low * (1 - u ** 2 / 2) * S.subs(z, u) ** 3, 0, R(1, 2), 31, R(11869, 10 ** 6)),
        ("[1/2,5/8]", f_low * (1 - u ** 2 / 2) * S.subs(z, 1 - u) ** 3, R(1, 2), R(5, 8), 31, R(30175, 10 ** 6)),
        ("[5/8,1]", R(15, 16) * (1 - u ** 2 / 2) * S.subs(z, 1 - u) ** 3, R(5, 8), 1, 23, R(39518, 10 ** 6)),
    ]
    total = 0
    for label, integrand, lo, hi, deg, bound in rows:
        poly = sp.Poly(sp.expand(pref_row * integrand), u)
        val = sp.integrate(poly.as_expr(), (u, lo, hi))
        total += val
        record(g, f"row {label}: degree {deg}, integral > {frac_str(bound)}",
               poly.degree() == deg and val > bound, f"integral ~ {float(val):.8f}")
    record(g, "rows sum > 163/2000 > 2/25 > 3/40", total > R(163, 2000) and R(163, 2000) > R(2, 25) > R(3, 40),
           f"sum ~ {float(total):.8f}")
    # float estimate of the true eta_+ for context
    N = 20000
    acc = 0.0
    for k in range(N):
        uu = (k + 0.5) / N
        ff = uu ** 4 * (3 + 5 * uu ** 2 + 6 * uu ** 4) if uu <= 5 / 8 else 15 / 16
        acc += ff * (1 - uu ** 2 / 2) * math.sin(math.pi * uu) ** 3
    eta = 9 * math.pi / 48 * acc / N
    record(g, "[float] eta_+ (true integral) exceeds certified sum", eta > float(total), f"eta_+ ~ {eta:.6f}; 3/40 = 0.075")


def check_moment():
    g = "moment obstruction (Lemma 4.7)"
    zz = sp.Symbol("zz", positive=True)
    H = sp.sqrt(zz) * (1 + zz ** 2 / 40 - zz ** 4 / 1152)
    Phi = 16 * H ** 2 + 9 * zz * (1 - zz)
    L = R(3, 8) + R(3, 64) * zz ** 2 - R(35, 1024) * zz ** 4
    Vp = R(24, 5) - R(16, 15) * zz ** 2 - R(7, 48) * zz ** 4 + R(7, 1152) * zz ** 6
    record(g, "H''' = L z^(-5/2)", sp.simplify(sp.diff(H, zz, 3) - L * zz ** R(-5, 2)) == 0)
    record(g, "Phi''' = V", sp.simplify(sp.diff(Phi, zz, 3) - Vp) == 0)
    L2 = sp.expand(L.subs(zz, 2 * x ** 2))
    V2 = sp.expand(Vp.subs(zz, 2 * x ** 2))
    record(g, "L(2x^2) printed form", sp.expand(L2 - (R(3, 8) + R(3, 16) * x ** 4 - R(35, 64) * x ** 8)) == 0)
    record(g, "V(2x^2) printed form",
           sp.expand(V2 - (R(24, 5) - R(64, 15) * x ** 4 - R(7, 3) * x ** 8 + R(7, 18) * x ** 12)) == 0)
    hL, dL = bernstein_interval(L2, x, 0, 1, 8)
    record(g, "L(2x^2): degree 8 on [0,1], all coefficients > 1/100, least = 1/64",
           dL == 8 and min(hL) > R(1, 100) and min(hL) == R(1, 64), f"least={frac_str(min(hL))}")
    Dstar = sp.expand(R(88, 5) * L2 - R(17, 3) * x ** 5 * V2)
    mins = []
    for j in range(4):
        hD, dD = bernstein_interval(Dstar, x, R(j, 4), R(j + 1, 4), 17)
        mins.append(min(hD))
    least = min(mins)
    record(g, "D_*: degree 17 on four quarter-intervals, all > 2/5, least = 2459668689/5793382400",
           dD == 17 and least > R(2, 5) and least == R(2459668689, 5793382400), f"least={frac_str(least)}")
    record(g, "32 d >= 88/5 from d >= 11/20; 4 sqrt2 < 17/3",
           32 * R(11, 20) == R(88, 5) and 4 * sp.sqrt(2) < R(17, 3))
    record(g, "1+z^2/40-z^4/1152 >= 1+(31/1440)z^2 on [0,2]",
           all(v_ >= 0 for v_ in [sp.expand(z ** 2 / 40 - z ** 4 / 1152 - R(31, 1440) * z ** 2).subs(z, R(k, 10)) for k in range(21)])
           and sp.solve(sp.Eq(R(1, 40) - R(31, 1440), z ** 2 / 1152), z)[-1] >= 2)
    q = 25 + R(31, 45) * z ** 2 - R(346, 25) * z
    record(g, "25 + (31/45)z^2 - (346/25)z >= 17/225 on [0,2] (decreasing, value at 2)",
           q.subs(z, 2) == R(17, 225) and sp.diff(q, z).subs(z, 2) < 0)
    ww = sp.Symbol("ww")
    tm = (1 - ww ** 2) / (4 - ww ** 2)
    tp = (25 - 28 * ww - 6 * ww ** 2) / (80 - 28 * ww - 6 * ww ** 2)
    gap = sp.factor(sp.together(tp - tm))
    record(g, "t_+ - t_- numerator factors through (2-w)(10-37w)",
           sp.simplify(sp.numer(sp.together(tp - tm)) / ((2 - ww) * (10 - 37 * ww))).is_number, f"t+ - t- = {gap}")
    Rst = lambda X: 1 + sp.Integer(X) ** 4 / 10 - sp.Integer(X) ** 8 / 72 if isinstance(X, int) else 1 + X ** 4 / 10 - X ** 8 / 72
    Hw = lambda W_: sp.sqrt(sp.sympify(W_)) * (1 + sp.sympify(W_) ** 2 / 40 - sp.sympify(W_) ** 4 / 1152)
    xs = sp.Symbol("xs", positive=True)
    record(g, "H(2) - H(w) = sqrt2 (R*(1) - x R*(x)), w = 2x^2",
           sp.simplify(Hw(2) - Hw(2 * xs ** 2) - sp.sqrt(2) * (Rst(1) - xs * Rst(xs))) == 0)
    expected = {
        "-": R(58454914732902747377800095783827783501884053, 50000000000000000000000000000000000000000000),
        "+": R(132428032291164570287168821949356607977047, 770000000000000000000000000000000000000),
    }
    W2 = 2 * x ** 2
    pairs = {"-": (1 - W2 ** 2, 4 - W2 ** 2), "+": (25 - 28 * W2 - 6 * W2 ** 2, 80 - 28 * W2 - 6 * W2 ** 2)}
    for sgn, (A_, B_) in pairs.items():
        Pp = sp.expand(32 * A_ * (B_ - A_) * (Rst(1) - x * Rst(x)) ** 2
                       - 9 * ((B_ - A_) * (W2 ** 2 - W2) + 2 * A_) * B_)
        hP, dP = bernstein_interval(Pp, x, 0, R(37, 100), 22)
        record(g, f"P_{sgn}: degree 22 on [0,37/100], least coefficient matches printed value and > 1",
               dP == 22 and min(hP) == expected[sgn] and min(hP) > 1, f"least ~ {float(min(hP)):.6f}")
    record(g, "x = sqrt(w/2) <= 37/100 at w = 10/37", R(10, 37) / 2 <= R(37, 100) ** 2)
    zq = sp.Symbol("zq")
    record(g, "(1+z/2-z^2/8)^2 = 1+z-z^3/8+z^4/64",
           sp.expand((1 + zq / 2 - zq ** 2 / 8) ** 2 - (1 + zq - zq ** 3 / 8 + zq ** 4 / 64)) == 0)


def check_scalar():
    g = "scalar certificates (Lemma A.2)"
    h = h_CONST
    A0 = R(27, 320) * v * (R(15, 2) + R(2, 3) * v)
    L0 = R(9, 20) * v * (R(7, 4) - R(3, 4) * v)
    C0 = R(7, 5) * h - A0 - L0
    Q2 = sp.expand(4 * C0 * ((h - A0) * (2 - v) + R(2, 5) * h * v) - (2 - v) * (2 * A0 + L0) ** 2)
    for label, expr, deg, mins_expected in (
        ("C_0", C0, 2, (R(3971, 3200), R(1063, 1600))),
        ("4C_0(...) - (2-v)(2A_0+L_0)^2", Q2, 5, (R(101027, 20000), R(283729, 400000))),
    ):
        m1 = min(bernstein_interval(expr, v, 0, 1, deg)[0])
        m2 = min(bernstein_interval(expr, v, 1, 2, deg)[0])
        record(g, f"{label}: degree {deg}, interval minima {frac_str(m1)}, {frac_str(m2)} > 1/2",
               (m1, m2) == mins_expected and min(m1, m2) > R(1, 2))
    om, mu = R(27, 128), R(9, 32)
    A = R(67, 50) * (1 + u ** 2)
    G = R(27, 100) * (1 + u ** 2) * u ** 2 + 3 * om * (1 + u) ** 2 + mu * (1 + u) * (1 - u ** 3)
    Hh = R(27, 100) * (1 + u ** 2) + om / 12 * (17 + 19 * u ** 2) * (1 + u) ** 2 - mu * (1 + u) * (1 - u ** 3)
    Lq = om * (1 + u) ** 2 * (R(19, 3) + R(7, 2) * u ** 2) + R(3, 4) * (1 + u) * (1 + u ** 3)
    Zs = sp.expand(Lq ** 2 - 4 * A * (G + u ** 2 * Hh))
    checks = [
        ("G", G, 0, 1, 4, R(9, 10)),
        ("H", Hh, 0, 1, 4, R(1, 4)),
        ("-Z_*", -Zs, 0, R(1, 16), 8, R(13, 100)),
        ("64A^2u^2GH - Z_*^2", sp.expand(64 * A ** 2 * u ** 2 * G * Hh - Zs ** 2), R(1, 16), 1, 16, R(12, 100)),
    ]
    for label, expr, lo, hi, deg, bound in checks:
        hc, dg = bernstein_interval(sp.expand(expr), u, lo, hi, deg)
        record(g, f"{label}: degree {deg} on [{lo},{hi}], all coefficients >= {frac_str(bound)}",
               dg == deg and min(hc) >= bound, f"least ~ {float(min(hc)):.6f}")
    # identity (10/9)(h - 67/50 - 27/100 vb) = c
    record(g, "(10/9)(h - 67/50 - (27/100)vb) = 2/5 - (3/10)vb",
           sp.expand(R(10, 9) * (h - R(67, 50) - R(27, 100) * v * b) - c_expr(v, b)) == 0)
    # reduction of (20) to A/v + A u^2/b + G v + H b - L
    P = sp.Symbol("P", positive=True)
    Q = u * P
    M = 1 - R(3, 8) * (v - b)
    Mb = 1 - R(3, 8) * (b - v)
    gv = R(19, 3) - 3 * v - R(17, 12) * b
    gb = R(7, 2) - R(19, 12) * b
    lhs = (R(67, 50) + R(27, 100) * v * b) * (P ** 2 + Q ** 2) * (b * P ** 2 + v * Q ** 2)
    rhs = R(27, 128) * v * b * (P + Q) ** 2 * (gv * P ** 2 + gb * Q ** 2) + R(3, 4) * v * b * (P + Q) * (M * P ** 3 + Mb * Q ** 3)
    red = sp.simplify(sp.expand((lhs - rhs) / (v * b * P ** 4)) - (A / v + A * u ** 2 / b + G * v + Hh * b - Lq))
    record(g, "difference in (20) divided by v b P^4 equals A/v + A u^2/b + G v + H b - L", red == 0)
    # r0 bracket: 4r(r+3) - (r-1)(r+2)(r+1)^2 concave on [1,2], endpoints 16 and 4
    r0 = sp.Symbol("r0")
    br = 4 * r0 * (r0 + 3) - (r0 - 1) * (r0 + 2) * (r0 + 1) ** 2
    conc = sp.diff(br, r0, 2)
    record(g, "bracket 4r(r+3)-(r-1)(r+2)(r+1)^2: endpoints 16, 4; concave on [1,2]",
           br.subs(r0, 1) == 16 and br.subs(r0, 2) == 4 and all(conc.subs(r0, q) < 0 for q in (1, R(3, 2), 2)))
    sig = (3 * r0 - r0 ** 3) / 2
    gap = 2 - (r0 - 1) * (r0 + 2) / 2 * (1 + (1 + sig) / (2 * r0))
    record(g, "gap identity = (2-r)/(8r) * bracket",
           sp.simplify(gap - (2 - r0) / (8 * r0) * br) == 0)
    vv = sp.Symbol("vv", positive=True)
    record(g, "1+6v+v^2 - 4 sqrt(v)(1+v) = (sqrt(v)-1)^4",
           sp.expand(1 + 6 * vv + vv ** 2 - 4 * sp.sqrt(vv) * (1 + vv) - (sp.sqrt(vv) - 1) ** 4) == 0)


def check_hessian_algebra():
    g = "Hessian and coupling algebra (Lemma 5.4, Sec 6)"
    sg, rh, vv, bb = sp.symbols("sigma rho vv bb", real=True)
    s3 = sp.sqrt(3)
    Bv = sp.Matrix([[R(4, 3) * sg, -4 * rh / s3, 0], [-4 * rh / s3, -4 * sg, -1], [0, -1, 0]])
    CN = sp.Matrix([[R(4, 3), 0, -rh / s3], [0, -4, -sg], [-rh / s3, -sg, 0]])
    Hm = sp.diag(R(5, 3), 5, 1)
    EB_claim = sp.Matrix([[R(16, 15), 0, 4 * rh / (5 * s3)], [0, R(21, 5), 4 * sg / 5], [4 * rh / (5 * s3), 4 * sg / 5, R(1, 5)]])
    EB = (Bv * Hm.inv() * Bv).subs(rh ** 2, 1 - sg ** 2)
    record(g, "E_B/v^2 = B H^{-1} B with sigma^2+rho^2=1",
           sp.simplify((EB - EB_claim).subs(rh ** 2, 1 - sg ** 2)) == sp.zeros(3))
    Gv = ((-42 - 3 * bb ** 2 - R(10, 3) * vv ** 2) * Hm + 75 * vv * Bv + R(25, 3) * vv ** 2 * CN
          - R(100, 3) * vv ** 2 * EB_claim + 5 * vv ** 2 * sp.diag(1, 0, 0))
    M11 = sp.Matrix([
        [-70 - 5 * bb ** 2 + 100 * sg * vv - 25 * vv ** 2, -100 * s3 * rh * vv, -35 * rh * vv ** 2 / s3],
        [-100 * s3 * rh * vv, -210 - 15 * bb ** 2 - 300 * sg * vv - 190 * vv ** 2, -75 * vv - 35 * sg * vv ** 2],
        [-35 * rh * vv ** 2 / s3, -75 * vv - 35 * sg * vv ** 2, -42 - 3 * bb ** 2 - 10 * vv ** 2]])
    diffm = sp.simplify(Gv - M11)
    record(g, "matrix (11) equals G_v assembled from B, C_N, E_B, energy metric", diffm == sp.zeros(3),
           "" if diffm == sp.zeros(3) else f"difference={diffm}")
    # -d/dsigma of A_sigma in (21)
    m_, h_, d_, k_ = sp.symbols("m h delta kappa", real=True)
    lam = 6 * (sg * vv ** 2 + bb ** 2 - vv - bb) - 26 * d_
    K2 = m_ * (42 + 3 * bb ** 2 + 10 * vv ** 2) - h_ * lam
    K1 = 5 * K2 + m_ * (300 * vv * sg + 140 * vv ** 2) + 160 * h_ * d_ * vv * sg
    K12 = m_ * (75 * vv + 35 * vv ** 2 * sg) + 40 * h_ * d_ * vv
    Pk = 300 * m_ + 160 * h_ * d_
    Pl = 35 * m_ * vv
    P0 = Pk + 30 * h_ * vv
    wv = sp.Matrix([Pk, Pl])
    Asig = P0 * (vv * sp.Matrix([[K1, K12], [K12, K2]]) - k_ * sp.diag(5, 1)) - (1 + sg) * vv ** 2 * wv * wv.T
    claim = vv ** 2 * (sp.Matrix([30 * h_ * vv, -Pl]) * sp.Matrix([[30 * h_ * vv, -Pl]]) + sp.diag(0, 6 * h_ * vv * P0))
    record(g, "-d/dsigma A_sigma equals the printed PSD expression in (21)",
           sp.simplify(-sp.diff(Asig, sg) - claim) == sp.zeros(2))
    # axial boundary behaviour
    tt = sp.Symbol("tt")
    Vb, Wb = 1 + tt, 1 - tt
    record(g, "Theta(1+t,1-t) = t^2 - t^4", sp.expand(theta_expr(Vb, Wb) - (tt ** 2 - tt ** 4)) == 0)
    K = 4 + v ** 2 + b ** 2
    Qv = X_expr(v, b) + D_CONST / K + d1kap(v, b) + 2 * kap(v, b) / (3 * v)
    Qb = X_expr(b, v) + D_CONST / K + d1kap(b, v) + 2 * kap(b, v) / (3 * b)
    J = (d2kap(v, b) + d2kap(b, v)) / 2 - D_CONST / K
    ok = True
    orders = []
    for e_ in (Qv, Qb, J):
        ser = sp.series(sp.simplify(e_.subs({v: Vb, b: Wb}, simultaneous=True)), tt, 0, 2).removeO()
        orders.append(sp.simplify(ser))
        ok = ok and sp.simplify(ser) == 0
    record(g, "Q_v, Q_b, J = O(t^2) along v=1+t, b=1-t", ok, f"order<=1 parts={orders}")
    # |D0|^2 normalization in (16)
    vs, sgs = sp.symbols("vs sgs", positive=True)
    TmN2 = 6 * vs ** 2 - 2 * 6 * sgs * vs ** 3 + 6 * vs ** 4
    D02 = R(5, 12) * 36 * TmN2
    record(g, "2|D_0|^2/6 = 30 v^2 (1 - 2 sigma v + v^2)",
           sp.expand(2 * D02 / 6 - 30 * vs ** 2 * (1 - 2 * sgs * vs + vs ** 2)) == 0)


TRI = {"O": (0, 0), "S": (1, 0), "C": (1, 1), "U": (2, 0), "W0": (0, 2),
       "A": (R(1, 2), R(1, 2)), "B": (R(3, 2), R(1, 2)), "E": (1, R(1, 2))}


def tri(word):
    names = []
    i = 0
    while i < len(word):
        if word[i:i + 2] == "W0":
            names.append("W0"); i += 2
        else:
            names.append(word[i]); i += 1
    return [TRI[k] for k in names]


def matrix_rows(triple, verts, N):
    cs = [bernstein_triangle(e, verts, N) for e in triple]
    degs = [c[1] for c in cs]
    keys = cs[0][0].keys()
    zeros, diag_min, det_min = [], None, None
    for k in keys:
        r_, hh, ss = cs[0][0][k], cs[1][0][k], cs[2][0][k]
        if r_ == 0 and hh == 0 and ss == 0:
            zeros.append(k)
            continue
        dmin = min(r_, hh)
        det = r_ * hh - ss ** 2
        diag_min = dmin if diag_min is None else min(diag_min, dmin)
        det_min = det if det_min is None else min(det_min, det)
    return degs, zeros, diag_min, det_min, cs


def check_triangles():
    g = "matrix and boundary certificates (Lemma A.3)"
    h = h_CONST
    V, W = v, b
    m_ = m_expr(V, W)
    d0 = 2 - V - W
    Pk = 300 * m_ + 160 * h * d0
    Pl = 35 * m_ * V
    Y = m_ * (42 + 3 * W ** 2 + 10 * V ** 2) - h * (6 * (V ** 2 + W ** 2 - V - W) - 26 * d0)
    A1 = 5 * Y + m_ * (300 * V + 140 * V ** 2) + 160 * h * d0 * V
    A12 = m_ * (75 * V + 35 * V ** 2) + 40 * h * d0 * V
    k_ = kap(V, W)
    triA = [sp.expand((Pk + 30 * h * V) * (V * A1 - 5 * k_) - 2 * V ** 2 * Pk ** 2),
            sp.expand((Pk + 30 * h * V) * (V * Y - k_) - 2 * V ** 2 * Pl ** 2),
            sp.expand((Pk + 30 * h * V) * (V * A12) - 2 * V ** 2 * Pk * Pl)]
    tableA = {"OSC": (R(16000), R(53000000)), "OCW0": (R(890), R(3900000)), "SCU": (R(2400), R(3500000))}
    for wd, (dB, detB) in tableA.items():
        degs, zeros, dmin, detmin, _ = matrix_rows(triA, tri(wd), 8)
        record(g, f"A on {wd}: N=8, zeros=0, diag >= {dB}, det >= {detB}",
               max(degs) <= 8 and not zeros and dmin >= dB and detmin >= detB,
               f"min diag ~ {float(dmin):.4g}, min det ~ {float(detmin):.4g}")
    K = 4 + V ** 2 + W ** 2
    TH = theta_expr(V, W)
    Hv = sp.expand(8 * V * K * TH * (1 + V)
                   - (1 + 6 * V + V ** 2) * (V * D_CONST + K * (V * (X_expr(V, W) + d1kap(V, W)) + R(2, 3) * k_)))
    Hb = sp.expand(Hv.subs({v: b, b: v}, simultaneous=True))
    al = R(5, 4)
    Sst = 4 * (al + 1 / al) * V * W + (al * W * (1 - V) ** 2 + V * (1 - W) ** 2 / al) / 2
    third = sp.expand(Sst * (K / 2 * (d2kap(V, W) + d2kap(W, V)) - D_CONST))
    triB = [Hv, Hb, third]
    tableB = {"OAS": (9, 0, R(43), R(1050)), "ASE": (9, 0, R(43), R(490)), "ACE": (10, 1, R(2), R(21)),
              "SBE": (9, 0, R(43), R(1300)), "CBE": (10, 2, R(13, 100), R(4)), "SUB": (9, 0, R(5), R(290))}
    cbe_cs = None
    for wd, (N, nz, dB, detB) in tableB.items():
        degs, zeros, dmin, detmin, cs = matrix_rows(triB, tri(wd), N)
        if wd == "CBE":
            cbe_cs = cs
        record(g, f"B on {wd}: N={N}, zeros={nz}, diag >= {frac_str(dB)}, det >= {detB}",
               max(degs) <= N and len(zeros) == nz and dmin >= dB and detmin >= detB,
               f"zeros at {zeros}; min diag ~ {float(dmin):.4g}, min det ~ {float(detmin):.4g}")
    exp_cbe = {(8, 0): (R(11041, 810), R(4063, 810), R(60557, 16200)),
               (8, 1): (R(4328, 405), R(839, 405), R(3977, 2700)),
               (8, 2): (R(191, 81), R(191, 81), R(-1189, 1350))}
    ok = all(tuple(cbe_cs[q][0][k] for q in range(3)) == val for k, val in exp_cbe.items())
    record(g, "CBE example triples at (8,0),(8,1),(8,2) match the printed values", ok)
    Lv = sp.expand(10 * h * d0 * V - k_)
    cL, dL = bernstein_triangle(Lv, tri("OCU"), 6)
    zL = [k for k, c in cL.items() if c == 0]
    nzmin = min(c for c in cL.values() if c != 0)
    record(g, "L_v on OCU: N=6, single zero at vertex C (0,6), others >= 9/10",
           dL <= 6 and zL == [(0, 6)] and nzmin >= R(9, 10) and min(cL.values()) >= 0,
           f"least nonzero ~ {float(nzmin):.4g}")
    a_, s_ = V - 1, W - 1
    kb = kap(W, V)
    Fb = sp.expand(c_expr(V, W) * (D_CONST * (1 - d0 ** 2 / 4) * (V - W) ** 2 + 30 * h * d0 * (V ** 2 * a_ ** 2 + W ** 2 * s_ ** 2)
                                    + 6 * (V * a_ * k_ + W * s_ * kb) + 12 * d0 ** 2 * (10 * h * d0 * W - kb)) - TH ** 2)
    for wd, bound, zero_rule in (("OSC", R(19, 100), lambda i, j: i + j <= 2),
                                 ("SCU", R(9, 1000), lambda i, j: (9 - j <= 2) or (i, j) == (0, 6))):
        cF, dF = bernstein_triangle(Fb, tri(wd), 9)
        zeros = sorted(k for k, c in cF.items() if c == 0)
        expect = sorted(k for k in cF if zero_rule(*k))
        nz = min(c for c in cF.values() if c != 0)
        record(g, f"F + 12c delta^2 L_b on {wd}: N=9, zero pattern as printed, others >= {frac_str(bound)}",
               dF <= 9 and zeros == expect and nz >= bound and min(cF.values()) >= 0,
               f"{len(zeros)} zeros; least nonzero ~ {float(nz):.4g}")


def check_potential():
    g = "potential F (Lemma A.4)"
    h = h_CONST
    V, W = v, b
    d0 = 2 - V - W
    a_, s_ = V - 1, W - 1
    E0 = (D_CONST * (1 - d0 ** 2 / 4) * (V - W) ** 2 + 30 * h * d0 * (V ** 2 * a_ ** 2 + W ** 2 * s_ ** 2)
          + 6 * (a_ * V * kap(V, W) + s_ * W * kap(W, V)))
    F = sp.expand(c_expr(V, W) * E0 - theta_expr(V, W) ** 2)
    Fs = sp.expand(F.subs({v: 1 - n + t, b: 1 - n - t}, simultaneous=True))
    poly = sp.Poly(Fs, t)
    odd_zero = all(poly.coeff_monomial(t ** k) == 0 for k in range(1, 9, 2))
    record(g, "F_*(n,t) is even in t, degree 8", odd_zero and poly.degree() == 8)
    printed = {
        0: n ** 3 * (1 - n) * (53511 * n ** 4 - 151593 * n ** 3 + 222537 * n ** 2 - 83607 * n + 10256) / 240,
        1: n * (19389 * n ** 5 - 418926 * n ** 4 + 523719 * n ** 3 - 289776 * n ** 2 + 67782 * n + 10564) / 60,
        2: (-1260129 * n ** 4 + 1370598 * n ** 3 - 451164 * n ** 2 + 23442 * n + 74) / 60,
        3: (-12200 * n ** 2 + 2601 * n + 75) / 10,
        4: R(-23, 5),
    }
    fj = {}
    for j in range(5):
        fj[j] = sp.expand(poly.coeff_monomial(t ** (2 * j)))
        record(g, f"f_{j}(n) matches the printed polynomial", sp.expand(fj[j] - printed[j]) == 0)
    divs = {0: n ** 3 * (1 - n), 1: n * (1 - n), 2: 1 - n, 3: 1 - n, 4: 1 - n}
    table = {0: (4, R(3)), 1: (6, R(31)), 2: (7, R(1, 5)), 3: (7, R(12, 5)), 4: (7, R(9, 5))}
    for i in range(5):
        hi = sum(sp.binomial(i, j) / sp.binomial(4, j) * fj[j] * (1 - n) ** (2 * j) for j in range(i + 1))
        qi, rem = sp.div(sp.expand(hi), sp.expand(divs[i]), n)
        deg, bound = table[i]
        mins = [min(bernstein_interval(qi, n, R(k, 4), R(k + 1, 4), deg)[0]) for k in range(4)]
        record(g, f"q_{i} = h_{i}/d_{i}: exact division, degree {deg}, all coefficients >= {frac_str(bound)}",
               rem == 0 and sp.Poly(qi, n).degree() <= deg and min(mins) >= bound, f"least ~ {float(min(mins)):.5g}")
    record(g, "F(0,0) = f_0(1) = 0", F.subs({v: 0, b: 0}) == 0 and fj[0].subs(n, 1) == 0)
    record(g, "c >= 1/10 on the triangle (min at v=b=1)", c_expr(1, 1) == R(1, 10))


def check_curvature_numeric(trials: int = 400, seed: int = 7):
    """Float sanity checks of Lemma 2.1 using an explicit quaternionic model."""
    import numpy as np
    g = "[float] curvature algebra (Lemma 2.1)"
    rng = np.random.default_rng(seed)
    # left / right quaternion multiplication matrices on R^4
    def lmul(q):
        a, b_, c, d = q
        return np.array([[a, -b_, -c, -d], [b_, a, -d, c], [c, d, a, -b_], [d, -c, b_, a]])
    def rmul(q):
        a, b_, c, d = q
        return np.array([[a, -b_, -c, -d], [b_, a, d, -c], [c, -d, a, b_], [d, c, -b_, a]])
    I = [lmul(e) for e in np.eye(4)[1:]]
    J = [rmul(e) for e in np.eye(4)[1:]]
    comm = max(np.abs(Ii @ Jj - Jj @ Ii).max() for Ii in I for Jj in J)
    record(g, "left and right quaternionic triples commute", comm < 1e-12)
    min_gap, attain_err, worst_norm = np.inf, 0.0, 0.0
    def curv(tt, uu):
        Rt = np.zeros((4, 4, 4, 4))
        for s in range(3):
            Rt += 0.5 * (1 + tt[s]) * np.einsum("ik,jl->ikjl", I[s], I[s])
            Rt += 0.5 * (1 + uu[s]) * np.einsum("ik,jl->ikjl", J[s], J[s])
        return Rt
    def sec(Rt, e, f):
        return np.einsum("ikjl,i,k,j,l->", Rt, e, f, e, f)
    for _ in range(trials):
        tt = rng.normal(size=3); tt -= tt.mean(); tt *= rng.uniform(0, 1.2) / max(np.linalg.norm(tt) / np.sqrt(6), 1e-9)
        uu = rng.normal(size=3); uu -= uu.mean(); uu *= rng.uniform(0, 1.2) / max(np.linalg.norm(uu) / np.sqrt(6), 1e-9)
        Rt = curv(tt, uu)
        xx, yy = -tt.min(), -uu.min()
        pred = 1 - (xx + yy) / 2
        best = np.inf
        for _k in range(200):
            e = rng.normal(size=4); e /= np.linalg.norm(e)
            f = rng.normal(size=4); f -= f.dot(e) * e; f /= np.linalg.norm(f)
            best = min(best, sec(Rt, e, f))
        min_gap = min(min_gap, best - pred)
        # explicit minimizing plane from the lemma: alpha = (I_s + J_t)/2 with s,t the min eigen-indices
        alpha = (I[int(np.argmin(tt))] + J[int(np.argmin(uu))]) / 2
        U_, sv, Vt = np.linalg.svd(alpha)
        e, f = Vt[0], Vt[1]
        f -= f.dot(e) * e; f /= np.linalg.norm(f)
        attain_err = max(attain_err, abs(sec(Rt, e, f) - pred), abs(sv[2]) + abs(sv[3]))
        vv = np.linalg.norm(tt) / np.sqrt(6)
        worst_norm = max(worst_norm, max(vv - xx, xx - 2 * vv, 0))
    record(g, "random planes never go below 1-(x+y)/2", min_gap >= -1e-9, f"min(sampled - predicted) = {min_gap:.2e}")
    record(g, "the lemma's simple 2-form (I_s+J_t)/2 is rank 2 and attains 1-(x+y)/2", attain_err < 1e-9,
           f"max error {attain_err:.1e}")
    record(g, "v <= x <= 2v on random trace-free spectra", worst_norm < 1e-12)
    # Ricci check: Ric = 3 g
    Rt = np.zeros((4, 4, 4, 4))
    tt = np.array([0.3, -0.5, 0.2]); uu = np.array([-0.1, 0.4, -0.3])
    for s in range(3):
        Rt += 0.5 * (1 + tt[s]) * np.einsum("ik,jl->ikjl", I[s], I[s])
        Rt += 0.5 * (1 + uu[s]) * np.einsum("ik,jl->ikjl", J[s], J[s])
    Ric = np.einsum("ikil->kl", Rt)
    record(g, "contraction gives Ric = 3 g for the block model", np.allclose(Ric, 3 * np.eye(4)), f"Ric diag={np.round(np.diag(Ric), 6)}")
    S = rng.normal(size=(3, 3)); S = (S + S.T) / 2; S -= np.trace(S) / 3 * np.eye(3)
    S2 = S @ S; S2 -= np.trace(S2) / 3 * np.eye(3)
    record(g, "|(S^2)_0|^2 = |S|^4/6 for trace-free 3x3", abs(np.sum(S2 ** 2) - np.sum(S ** 2) ** 2 / 6) < 1e-10)


GROUPS = {
    "topology": check_topology,
    "models": check_model_spaces,
    "volume": check_volume,
    "moment": check_moment,
    "scalar": check_scalar,
    "algebra": check_hessian_algebra,
    "potential": check_potential,
    "triangles": check_triangles,
    "curvature": check_curvature_numeric,
}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", default="", help="comma-separated subset of: " + ",".join(GROUPS))
    ap.add_argument("--json", default="", help="write machine-readable results to this path")
    args = ap.parse_args()
    chosen = [s.strip() for s in args.only.split(",") if s.strip()] or list(GROUPS)
    t0 = time.time()
    for name in chosen:
        try:
            GROUPS[name]()
        except Exception as exc:  # report, do not hide
            record(name, "group raised an exception", False, repr(exc))
    passed = sum(r["passed"] for r in RESULTS)
    summary = {"checks": len(RESULTS), "passed": passed, "failed": len(RESULTS) - passed,
               "seconds": round(time.time() - t0, 1), "sympy": sp.__version__, "python": sys.version.split()[0]}
    print(json.dumps(summary))
    if args.json:
        with open(args.json, "w") as fh:
            json.dump({"summary": summary, "results": RESULTS}, fh, indent=2)
    return 0 if passed == len(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
