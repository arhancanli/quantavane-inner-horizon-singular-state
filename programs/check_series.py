"""Checks of the formulas of the paper with power series (mpmath, 34 digits; more for large l, 25 for the mean flux).

Radial equation:  (F chi')' + ( w^2 r^4/F - l(l+1) - m2 r^2 ) chi = 0,   F = -(Lambda/3)(r-ro)(r-rm)(r-rp)(r-rc),
m2 = m^2.  Solutions are found from their Frobenius series at a horizon and continued by Taylor series.
Each check has a control, a wrong variant that the test has to reject.  This tests formulas and numbers, not the estimates.

Run:  ./run_and_check.sh python3 check_series.py       (a few minutes)
"""
import random
import sys
import time
from mpmath import mp, mpf, mpc, pi, exp, log, sinh, cosh, cos, sqrt, coth, quad

mp.dps = 34
START = time.time()
BAD = []


def report(name, good, control_rejected, text):
    ok = bool(good) and bool(control_rejected)
    if not ok:
        BAD.append(name)
    print(("ok      " if ok else "FAILED  ") + name + ": " + text + "  [%.0f s]" % (time.time() - START), flush=True)


def conv(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def shift(p, r0):
    """coefficients of p(r0 + x)"""
    q = list(p)
    n = len(q)
    for i in range(n - 1):
        for j in range(n - 2, i - 1, -1):
            q[j] += r0 * q[j + 1]
    return q


class Hole:
    def __init__(s, rm, rp, rc):
        s.rm, s.rp, s.rc = mpf(rm), mpf(rp), mpf(rc)
        s.ro = -(s.rm + s.rp + s.rc)
        s.H2 = 1 / (s.rm**2 + s.rp**2 + s.rc**2 + s.rm * s.rp + s.rm * s.rc + s.rp * s.rc)      # Lambda/3
        F = [mpf(1)]
        for r in (s.ro, s.rm, s.rp, s.rc):
            F = conv(F, [-r, mpf(1)])
        s.F = [-s.H2 * c for c in F]
        s.dF = [i * c for i, c in enumerate(s.F)][1:]
        s.k = {n: abs(s.ev(s.dF, r)) / (2 * r * r) for n, r in (('-', s.rm), ('+', s.rp), ('c', s.rc), ('o', s.ro))}
        # r^2/F = sum of residues/(r - r_i); s = sum residue*ln|r - r_i|
        s.res = [(s.rp, 1 / (2 * s.k['+'])), (s.rm, -1 / (2 * s.k['-'])), (s.rc, -1 / (2 * s.k['c'])), (s.ro, 1 / (2 * s.k['o']))]
        s.sing = [s.ro, s.rm, s.rp, s.rc]
        s.M = -s.F[1] / 2
        s.Q = sqrt(s.F[0])

    @staticmethod
    def ev(p, r):
        return sum(c * r**i for i, c in enumerate(p))

    def coef(s, w, l, m2):
        P, Q = conv(s.F, s.F), conv(s.F, s.dF)
        C = [-c for c in conv([l * (l + 1), 0, m2], s.F)]
        C[4] += w * w
        return P, Q, C

    def x(s, w):
        return {n: pi * w / s.k[n] for n in '-+co'}


def frobenius(h, w, l, m2, ri, sgn, r):
    """chi = e^{sgn i w s}/r at the horizon ri, evaluated at the real point r; returns chi, chi'"""
    P, Q, C = [shift(p, ri) for p in h.coef(w, l, m2)]
    res = [v for q, v in h.res if q == ri][0]
    rho = mpc(0, sgn * w * res)
    x = r - ri
    a = [mpc(1)]
    val, der, xp, small, n = mpc(1), rho, mpf(1), 0, 0
    while small < 6 and n < 1500:
        n += 1
        S = 0
        for j in range(1, min(n, 8) + 1):
            e = rho + n - j
            t = 0
            if j + 2 < len(P):
                t += P[j + 2] * e * (e - 1)
            if j + 1 < len(Q):
                t += Q[j + 1] * e
            if j < len(C):
                t += C[j]
            S += t * a[n - j]
        e = rho + n
        a.append(-S / (P[2] * e * (e - 1) + Q[1] * e + C[0]))
        xp *= x
        t = a[n] * xp
        val += t
        der += e * t
        small = small + 1 if abs(t) * (n + 1) < mpf(10)**(-mp.dps) * abs(val) else 0
    phase = sgn * w * sum(v * log(abs(ri - q)) for q, v in h.res if q != ri) + sgn * w * res * log(abs(x))
    f = exp(mpc(0, phase)) / ri
    return val * f, der * f / x


def taylor(PQC, r0, y, r1):
    P, Q, C = [shift(p, r0) for p in PQC]
    x = r1 - r0
    a = [y[0], y[1]]
    val, der, xp, small, n = a[0] + a[1] * x, a[1], x, 0, -1
    while small < 6 and n < 1500:
        n += 1
        S = 0
        for j in range(1, min(n + 1, len(P) - 1) + 1):
            S += P[j] * (n - j + 2) * (n - j + 1) * a[n - j + 2]
        for j in range(0, min(n, len(Q) - 1) + 1):
            S += Q[j] * (n - j + 1) * a[n - j + 1]
        for j in range(0, min(n, len(C) - 1) + 1):
            S += C[j] * a[n - j]
        a.append(-S / (P[0] * (n + 2) * (n + 1)))
        der += (n + 2) * a[n + 2] * xp
        xp *= x
        t = a[n + 2] * xp
        val += t
        small = small + 1 if abs(t) * (n + 3) < mpf(10)**(-mp.dps) * (abs(val) + abs(der)) else 0
    return val, der


def go(h, PQC, y, r0, r1):
    r = r0
    while r != r1:
        d = min(abs(r - q) for q in h.sing) * mpf('0.5')
        L = abs(r1 - r)
        nr = r1 if L <= d else r + (r1 - r) * d / L
        y = taylor(PQC, r, y, nr)
        r = nr
    return y


def interior(h, w, l, m2):
    """u_+^- = T2 u_-^- + R2 u_-^+"""
    r = (h.rm + h.rp) / 2
    F = h.ev(h.F, r)
    wr = lambda a, b: F * (a[0] * b[1] - b[0] * a[1])
    p = frobenius(h, w, l, m2, h.rp, -1, r)
    m, q = (frobenius(h, w, l, m2, h.rm, e, r) for e in (-1, 1))
    return wr(p, q) / (2j * w), wr(m, p) / (2j * w)


def exterior(h, w, l, m2):
    """u_+^+ + R u_+^- = T u_c^+"""
    d = min(h.rp - h.rm, h.rc - h.rp) / 2
    ra, rb = h.rp + d, h.rc - (h.rc - h.rp) / 2
    F = h.ev(h.F, ra)
    wr = lambda a, b: F * (a[0] * b[1] - b[0] * a[1])
    a, b = (frobenius(h, w, l, m2, h.rp, e, ra) for e in (-1, 1))
    c = go(h, h.coef(w, l, m2), frobenius(h, w, l, m2, h.rc, 1, rb), rb, ra)
    al, be = wr(a, c) / (2j * w), wr(c, b) / (2j * w)
    return 1 / al, be / al


def n_direct(h, w, T, R, T2, R2):
    x = h.x(w)
    A, B, tau = abs(T2)**2, abs(R2)**2, abs(T)**2
    return tau * A * coth(x['c']) + (abs(R)**2 * A + B) * coth(x['+']) + 2 * (R * T2 * R2).real / sinh(x['+']) - coth(x['-'])


def n_short(h, w, T, T2, R2):
    x = h.x(w)
    return abs(T)**2 * ((abs(T2)**2 + abs(R2)**2) * coth(x['c']) - coth(x['-']))


def trace_pm(h, w, T2):
    x = h.x(w)
    return 2 * cosh(x['-'] + x['+']) - 4 * abs(T2)**2 * sinh(x['-']) * sinh(x['+'])


def n_long(h, w, T, T2, d):
    x = h.x(w)
    psi = cosh(x['-'] + x['+'] - x['c']) - cosh(x['c']) * trace_pm(h, w, T2) + d / 2
    return abs(T)**2 * psi / (2 * sinh(x['-']) * sinh(x['+']) * sinh(x['c']))


def big_loop(h, w, l, m2, N=40):
    """trace of the continuation around r_-, r_+, r_c"""
    PQC = h.coef(w, l, m2)
    r1, r2 = h.rm / 2, h.rc + (h.rc - h.rp) / 2
    c, R = (r1 + r2) / 2, (r2 - r1) / 2
    path = [c + R * exp(2j * pi * k / N) for k in range(N)]
    path.append(path[0])
    a, b = (mpc(1), mpc(0)), (mpc(0), mpc(1))
    for p, q in zip(path, path[1:]):
        a, b = go(h, PQC, a, p, q), go(h, PQC, b, p, q)
    return a[0] + b[1]


# ---------------------------------------------------------------- 1. surface gravities
random.seed(7)
worst, order, ctrl = 0, True, mpf(10)
for _ in range(200):
    a, b, c = sorted(random.uniform(0.05, 5) for _ in range(3))
    if b - a < 0.01 or c - b < 0.01:
        continue
    k = Hole(a, b, c).k
    worst = max(worst, abs(1 / k['+'] + 1 / k['o'] - 1 / k['-'] - 1 / k['c']) * k['+'])
    order = order and k['-'] > k['+']
    ctrl = min(ctrl, abs(1 / k['+'] - 1 / k['o'] - 1 / k['-'] - 1 / k['c']) * k['+'])
report("1 surface gravities", worst < mpf(10)**-25 and order, ctrl > mpf(10)**-6,
       "relation of the four: error %s, kappa_- > kappa_+ in all cases, control %s" % (mp.nstr(worst, 2), mp.nstr(ctrl, 2)))

# ---------------------------------------------------------------- 2. and 3. the exact formulas
e_long = e_short = e_d = mpf(0)
c_long = c_d = mpf(10)
count = 0
for rm, rc in (('0.7', '2.2'), ('0.95', '2'), ('0.3', '5'), ('0.9', '12')):
    h = Hole(rm, 1, rc)
    for name, m2 in (('0', mpf(0)), ('2L/3', 2 * h.H2), ('0.3', mpf('0.3'))):
        for l in (0, 1, 2):
            for small, w in ((True, mpf('0.3') * min(h.k[q] for q in '-+c')), (False, h.k['-'] * mpf('0.8'))):
                T, R = exterior(h, w, l, m2)
                T2, R2 = interior(h, w, l, m2)
                d = big_loop(h, w, l, m2).real
                n = n_direct(h, w, T, R, T2, R2)
                count += 1
                e_long = max(e_long, abs(n_long(h, w, T, T2, d) / n - 1))
                if small:                       # for large w the term with d is exponentially small
                    c_long = min(c_long, abs(n_long(h, w, T, T2, -d) / n - 1))
                q = abs(d / (2 * cosh(h.x(w)['o'])) - 1)
                if name == '0.3':
                    c_d = min(c_d, q) if small else c_d
                else:
                    e_d = max(e_d, q)
                    e_short = max(e_short, abs(n_short(h, w, T, T2, R2) / n - 1))
report("2 formula for n_l, every mass", e_long < mpf(10)**-10, c_long > mpf(10)**-4,
       "%d cases, relative error %s, control (sign of d) %s" % (count, mp.nstr(e_long, 2), mp.nstr(c_long, 2)))
report("3 short formula for m^2 = 0 and 2 Lambda/3", e_short < mpf(10)**-10 and e_d < mpf(10)**-20, c_d > mpf(10)**-3,
       "relative error %s; d = 2 cosh x_o up to %s, control (m^2 = 0.3) %s" % (mp.nstr(e_short, 2), mp.nstr(e_d, 2), mp.nstr(c_d, 2)))

# ---------------------------------------------------------------- 4. large l
h, m2 = Hole('0.7', 1, '2.2'), mpf('0.3')
rho = sqrt(mpc(mpf(9) / 4 - m2 / h.H2))


def half(ri, sign, ends):
    """integral of |F|^(-1/2) from the root ri in the direction sign, with r = ri + sign t^2"""
    def g(t):
        p = h.H2
        for q in h.sing:
            if q != ri:
                p *= abs(ri + sign * t * t - q)
        return 2 / sqrt(p)
    return quad(g, ends)


mid = sqrt((h.rp - h.rm) / 2)
Th = half(h.rm, 1, [0, mid]) + half(h.rp, -1, [0, mid])
Thp = half(h.ro, -1, [0, 1, 10, mp.inf])
w = mpf('0.1')
e1, e2, c2 = [], [], []
for l in (8, 16):
    mp.dps = 34 + 4 * l
    N = l + mpf(1) / 2
    T2, R2 = interior(h, w, l, m2)
    e1.append(abs(trace_pm(h, w, T2) + 2 * cos(2 * N * Th)) * N)
    y = big_loop(h, w, l, m2).real / 2 - cosh(h.x(w)['o'])
    z = 2 * (cos(pi * rho)).real * cos(2 * N * Thp)
    e2.append(abs(y - z) * N / abs(cos(pi * rho)))
    c2.append(abs(y + z) * N / abs(cos(pi * rho)))
mp.dps = 34
report("4 large l", max(e1) < 6 and max(e2) < 6, max(c2) > 12,
       "(l+1/2)*error for l = 8, 16: %s; %s; control (other sign) %s" % tuple([mp.nstr(q, 3) for q in v] for v in (e1, e2, c2)))

# ---------------------------------------------------------------- 5. and 6. the mean flux
GL = {}


def nodes(n):
    """Gauss-Legendre nodes and weights on [-1, 1]"""
    if n not in GL:
        out = []
        for i in range(1, n + 1):
            x = cos(pi * (i - mpf(1) / 4) / (n + mpf(1) / 2))
            for _ in range(8):
                p0, p1 = mpf(1), x
                for k in range(2, n + 1):
                    p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                dp = n * (x * p1 - p0) / (x * x - 1)
                x -= p1 / dp
            out.append((x, 2 / ((1 - x * x) * dp * dp)))
        GL[n] = out
    return GL[n]


def panels(h, n):
    """nodes on [0, k], [k, 2k], [2k, 4k], ..., k = smallest surface gravity: one long interval would not resolve n_l near w = 0"""
    a, c, W = mpf(0), min(h.k[q] for q in '-+c'), mpf(5) * max(h.k['-'], h.k['c'])
    while a < W:
        c = min(c, W)
        for x, g in nodes(n):
            yield a + (c - a) * (x + 1) / 2, g * (c - a) / 2
        a, c = c, 2 * c


def moments(h, m2, lmax=1, n=8):
    """K and the second moment sum(2l+1) int w (w^2 + kappa_-^2) n_l dw, with its absolute size, all times 1/(16 pi^2 r_-^2)"""
    K = S = A = mpf(0)
    for l in range(lmax + 1):
        for w, g in panels(h, n):
            T, _ = exterior(h, w, l, m2)
            T2, R2 = interior(h, w, l, m2)
            y = (2 * l + 1) * g * w * n_short(h, w, T, T2, R2)
            K += y
            S += y * (w * w + h.k['-']**2)
            A += abs(y) * (w * w + h.k['-']**2)
    c = 1 / (16 * pi**2 * h.rm**2)
    return K * c, S * c, A * c


def with_ratio(theta, rc):
    """hole with r_+ = 1, given r_c and kappa_-/kappa_c = theta"""
    a, b = mpf('0.01'), 1 - mpf(10)**-12
    for _ in range(90):
        c = (a + b) / 2
        k = Hole(c, 1, rc).k
        if k['-'] > theta * k['c']:
            a = c
        else:
            b = c
    return Hole((a + b) / 2, 1, rc)


mp.dps = 25
h1, h2 = with_ratio(1, 100), with_ratio(2, 100)
v1, v2 = (moments(h, 2 * h.H2)[0] * 16 * pi**2 * h.rm**2 / h.H2**2 for h in (h1, h2))
report("5 mean flux near ratio 1 and 2, r_c = 100, m^2 = 2 Lambda/3", v1 > 0 and abs(v1) < mpf('0.01') and abs(v2 / mpf('-0.5') - 1) < mpf('0.1'),
       abs(v2 / mpf('0.5') - 1) > mpf('0.1'), "scaled values %s (limit 0) and %s (limit -1/2)" % (mp.nstr(v1, 4), mp.nstr(v2, 4)))

t0, t1 = mpf(1), mpf('1.06')
h = with_ratio(t0, 20)
f0 = moments(h, 2 * h.H2)[0]
h = with_ratio(t1, 20)
f1, S0, A0 = moments(h, 2 * h.H2)
first = f0 > 0 > f1
for _ in range(5):                                             # secant steps
    if abs(f1) < mpf(10)**-6 * h.H2**2 / (16 * pi**2):
        break
    t0, t1, f0 = t1, t1 - f1 * (t1 - t0) / (f1 - f0), f1
    h = with_ratio(t1, 20)
    f1, S0, A0 = moments(h, 2 * h.H2)
report("6 a hole with vanishing mean flux, r_c = 20, m^2 = 2 Lambda/3", first and abs(f1) < mpf(10)**-6 * h.H2**2 / (16 * pi**2) and 1 < t1 < mpf('1.06'),
       abs(S0) > mpf('0.05') * A0, "kappa_-/kappa_c = %s, |Q|/M = %s; there the next moment is %s of its absolute size" %
       (mp.nstr(t1, 6), mp.nstr(h.Q / h.M, 8), mp.nstr(S0 / A0, 3)))

# ---------------------------------------------------------------- 7. equal temperatures of event and cosmological horizon
# |Q| = M = 1: f = 0 gives H r^2 - r + 1 = 0 for r_+, r_c and H r^2 + r - 1 = 0 for r_-;  Lambda M^2 = 0.14
H = sqrt(mpf('0.14') / 3)
h = Hole((-1 + sqrt(1 + 4 * H)) / (2 * H), (1 - sqrt(1 - 4 * H)) / (2 * H), (1 + sqrt(1 - 4 * H)) / (2 * H))
a7 = [moments(h, m2, 1, 6)[0] for m2 in (mpf(0), 2 * h.H2)]
b7 = [moments(h, m2, 1, 9)[0] for m2 in (mpf(0), 2 * h.H2)]
report("7 mean flux at |Q| = M = 1, Lambda = 0.14", abs(h.M - 1) < mpf(10)**-15 and abs(h.k['+'] / h.k['c'] - 1) < mpf(10)**-15
       and all(abs(p / q - 1) < mpf(10)**-4 for p, q in zip(a7, b7)) and max(b7) < 0, abs(b7[0] / b7[1] - 1) > 1,
       "K = %s for m = 0, %s for m^2 = 2 Lambda/3 (9 nodes in each panel; with 6: %s, %s)" % tuple(mp.nstr(q, 7) for q in b7 + a7))

print("RESULT ALL CHECKS PASSED" if not BAD else "RESULT NOT PASSED: " + "; ".join(BAD))
sys.exit(1 if BAD else 0)
