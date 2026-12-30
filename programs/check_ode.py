"""Second program: the exact formulas and the mean flux with a differential equation solver in double precision (numpy, scipy).

It uses the tortoise coordinate s and the first order system for (u, u_s), and for the trace d a path in the complex r-plane.
Nothing is shared with check_series.py.  Each check has a control, a wrong variant that the test has to reject.

Run:  ./run_and_check.sh python3 check_ode.py       (about one or two minutes)
"""
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

START = time.time()
BAD = []


def report(name, good, control_rejected, text):
    ok = bool(good) and bool(control_rejected)
    if not ok:
        BAD.append(name)
    print(("ok      " if ok else "FAILED  ") + name + ": " + text + "  [%.0f s]" % (time.time() - START), flush=True)


class Hole:
    """roots of F = r^2 f; for Lambda = 0 give rc = None"""

    def __init__(self, rm, rp, rc):
        self.rm, self.rp, self.rc = rm, rp, rc
        if rc is None:
            self.H2, self.roots = 0.0, [rm, rp]
            self.M, self.Q2 = (rm + rp) / 2, rm * rp
        else:
            self.H2 = 1 / (rm**2 + rp**2 + rc**2 + rm * rp + rm * rc + rp * rc)
            self.roots = [rm, rp, rc, -(rm + rp + rc)]
            self.M = self.H2 * (rm + rp) * (rm + rc) * (rp + rc) / 2
            self.Q2 = self.H2 * rm * rp * rc * (rm + rp + rc)
        self.res = {q: q * q / self.dF(q) for q in self.roots}
        self.k = {q: 1 / (2 * abs(v)) for q, v in self.res.items()}

    def F(self, r):
        return r * r - 2 * self.M * r + self.Q2 - self.H2 * r**4

    def dF(self, r):
        return 2 * r - 2 * self.M - 4 * self.H2 * r**3

    def f_from(self, ri, d):
        """f(ri + d), without loss of digits for small d"""
        r = ri + d
        g = 1.0 if self.rc is None else -self.H2
        for q in self.roots:
            if q != ri:
                g = g * (r - q)
        return g * d / (r * r)

    def V(self, r, f, l, m2):
        return f * (l * (l + 1) / r**2 + 2 * self.M / r**3 - 2 * self.Q2 / r**4 - 2 * self.H2 + m2)

    def s_start(self, ri, d):
        return sum(v * (np.log(abs(d)) if q == ri else np.log(abs(ri + d - q))) for q, v in self.res.items())


def wave(h, ri, d0, sgn, w, l, m2, s1):
    """u = e^{sgn i w s} near the horizon ri (start at ri + d0), integrated to the coordinate s1; returns r, u, u_s"""
    s0, side = h.s_start(ri, d0), np.sign(d0)
    e = np.exp(1j * sgn * w * s0)

    def rhs(s, y):                                             # y[0] = ln|r - ri|, so no digits of r - ri are lost
        d = side * np.exp(y[0])
        f = h.f_from(ri, d)
        v = h.V(ri + d, f, l, m2) - w * w
        return [f / d, y[3], y[4], v * y[1], v * y[2]]

    u, us = e, 1j * sgn * w * e
    o = solve_ivp(rhs, (s0, s1), [np.log(abs(d0)), u.real, u.imag, us.real, us.imag], method='DOP853', rtol=1e-12, atol=1e-14)
    y = o.y[:, -1]
    return ri + side * np.exp(y[0]), y[1] + 1j * y[2], y[3] + 1j * y[4]


def interior(h, w, l, m2):
    S = 0.5 * 32 / h.k[h.rm]                                   # there r - r_- ~ e^{-32}
    _, u, us = wave(h, h.rp, -1e-13, -1, w, l, m2, S)
    return (u - us / (1j * w)) / 2 * np.exp(1j * w * S), (u + us / (1j * w)) / 2 * np.exp(-1j * w * S)


def exterior(h, w, l, m2):
    sm = 0.0
    r1, a, as_ = wave(h, h.rp, 1e-13, -1, w, l, m2, sm)        # u_+^-
    r2, c, cs = wave(h, h.rc, -1e-13, 1, w, l, m2, sm)         # u_c^+
    assert abs(r1 - r2) < 1e-7
    al = (a * cs - c * as_) / (2j * w)                          # u_c^+ = al u_+^+ + be u_+^-
    be = (c * np.conj(as_) - np.conj(a) * cs) / (2j * w)
    return 1 / al, be / al


def big_loop(h, w, l, m2):
    r1, r2 = h.rm / 2, h.rc + (h.rc - h.rp) / 2
    c, R = (r1 + r2) / 2, (r2 - r1) / 2

    def rhs(t, y):
        r = c + R * np.exp(1j * t)
        F = h.F(r)
        g = l * (l + 1) + m2 * r * r - w * w * r**4 / F
        dr = 1j * R * np.exp(1j * t)
        return dr * np.array([y[1] / F, g * y[0], y[3] / F, g * y[2]])

    y = solve_ivp(rhs, (0, 2 * np.pi), np.array([1, 0, 0, 1], complex), method='DOP853', rtol=1e-12, atol=1e-13).y[:, -1]
    return (y[0] + y[3]).real


coth = lambda x: 1 / np.tanh(x)


def compare(h, w, l, m2, loop):
    T, R = exterior(h, w, l, m2)
    T2, R2 = interior(h, w, l, m2)
    xm, xp, xc = (np.pi * w / h.k[q] for q in (h.rm, h.rp, h.rc))
    A, B, tau = abs(T2)**2, abs(R2)**2, abs(T)**2
    direct = tau * A * coth(xc) + (abs(R)**2 * A + B) * coth(xp) + 2 * (R * T2 * R2).real / np.sinh(xp) - coth(xm)
    short = tau * ((A + B) * coth(xc) - coth(xm))
    out = [direct, short, abs(tau + abs(R)**2 - 1) + abs(A - B - 1)]
    if loop:
        d = big_loop(h, w, l, m2)
        tr = 2 * np.cosh(xm + xp) - 4 * A * np.sinh(xm) * np.sinh(xp)
        for sign in (1, -1):
            out.append(tau * (np.cosh(xm + xp - xc) - np.cosh(xc) * tr + sign * d / 2) / (2 * np.sinh(xm) * np.sinh(xp) * np.sinh(xc)))
    return out


e_long = e_short = e_flux = 0.0
c_long = c_short = 10.0
count = 0
for rm, rc in ((0.7, 2.2), (0.95, 2.0), (0.4, 4.0)):
    h = Hole(rm, 1.0, rc)
    for kind, m2 in enumerate((0.0, 2 * h.H2, 0.3)):
        for l in (0, 1):
            for small, w in ((True, 0.3 * min(h.k[q] for q in (rm, 1.0, rc))), (False, 0.7 * h.k[rm])):
                direct, short, flux_err, good, bad = compare(h, w, l, m2, True)
                e_flux = max(e_flux, flux_err)
                if abs(direct) < 1e-4:                         # there the first formula loses its digits in double precision
                    continue
                count += 1
                e_long = max(e_long, abs(good / direct - 1))
                if small:                                      # for large w the term with d is exponentially small
                    c_long = min(c_long, abs(bad / direct - 1))
                if kind < 2:
                    e_short = max(e_short, abs(short / direct - 1))
                elif small:
                    c_short = min(c_short, abs(short / direct - 1))
report("1 formula for n_l, every mass", e_long < 1e-5 and e_flux < 1e-7 and count >= 15, c_long > 1e-3,
       "%d of 36 cases with |n_l| > 1e-4, relative error %.1e, flux relations %.1e, control (sign of d) %.1e" % (count, e_long, e_flux, c_long))
report("2 short formula for m^2 = 0 and 2 Lambda/3", e_short < 1e-5, c_short > 1e-4,
       "relative error %.1e, control (used for m^2 = 0.3) %.1e" % (e_short, c_short))

# interior coefficient at zero frequency for Lambda = 0, m = 0
h = Hole(0.5, 1.0, None)
want = (1 - 0.25)**2 / (4 * 0.25)
got = [abs(interior(h, 0.001 * h.k[0.5], l, 0.0)[1])**2 for l in (0, 1, 2)]
report("3 B_l(0) for Lambda = 0, m = 0", max(abs(g / want - 1) for g in got) < 5e-3, max(abs(4 * 0.5 * g / (1 - 0.5)**2 - 1) for g in got) > 5e-3,
       "l = 0, 1, 2: %.5f %.5f %.5f, formula %.5f" % (*got, want))


def flux(h, m2, lmax=1, n=10):
    """sum over l of (2l+1) int w n_l dw; panels [0, k], [k, 2k], [2k, 4k], ... with k = smallest surface gravity"""
    x, g = np.polynomial.legendre.leggauss(n)
    a, c, W, tot = 0.0, min(h.k[q] for q in (h.rm, h.rp, h.rc)), 5 * max(h.k[h.rm], h.k[h.rc]), 0.0
    while a < W:
        c = min(c, W)
        for y, z in zip(x, g):
            w = a + (c - a) * (y + 1) / 2
            tot += sum((2 * l + 1) * z * (c - a) / 2 * w * compare(h, w, l, m2, False)[1] for l in range(lmax + 1))
        a, c = c, 2 * c
    return tot


def with_ratio(theta, rc):
    return Hole(brentq(lambda a: Hole(a, 1.0, rc).k[a] - theta * Hole(a, 1.0, rc).k[rc], 0.05, 1 - 1e-9), 1.0, rc)


v = [flux(h, 2 * h.H2) / h.H2**2 for h in (with_ratio(1.0, 30.0), with_ratio(2.0, 30.0))]
report("4 sign of the mean flux, r_c = 30, m^2 = 2 Lambda/3", 0 < v[0] < 0.02 and abs(v[1] + 0.5) < 0.1, abs(v[1] + 1.5) > 0.1,
       "scaled values at kappa_-/kappa_c = 1, 2: %.4f, %.4f (limits 0, -1/2; for m = 0 the second limit would be -3/2)" % tuple(v))

h = Hole(*[(-1 + np.sqrt(1 + 4 * H)) / (2 * H) if i == 0 else (1 + i * np.sqrt(1 - 4 * H)) / (2 * H) for H in [np.sqrt(0.14 / 3)] for i in (0, -1, 1)])
K = [[flux(h, m2, 1, n) / (16 * np.pi**2 * h.rm**2) for n in (7, 10)] for m2 in (0.0, 2 * h.H2)]
report("5 mean flux at |Q| = M = 1, Lambda = 0.14", abs(h.M - 1) < 1e-12 and all(abs(p / q - 1) < 1e-4 and q < 0 for p, q in K), abs(K[0][1] / K[1][1] - 1) > 1,
       "K = %.6e for m = 0, %.6e for m^2 = 2 Lambda/3 (10 nodes in each panel; with 7: %.6e, %.6e)" % (K[0][1], K[1][1], K[0][0], K[1][0]))

print("RESULT ALL CHECKS PASSED" if not BAD else "RESULT NOT PASSED: " + "; ".join(BAD))
sys.exit(1 if BAD else 0)
