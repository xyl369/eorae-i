"""Independent, conservative cue bounds and an asymptotic trial pulse.
Python 3.12, python-flint 0.9.0. No network or dataset. Do not use -O.
Uses the double-angle tangent method of timing.py.
"""

from flint import arb as R
from flint import ctx

ctx.prec = 224
if not __debug__:
    raise RuntimeError("Run without -O to retain the mathematical checks.")

one = R(1)
weights = (R(2) / 3, R(1) / 3)


def show(name, *vals):
    print(name, *(v.str(18) for v in vals))


def norm(x, y):
    return (x * x + y * y).sqrt()


def direction(c):
    return [(one, R(0)), (c, (1 - c * c).sqrt())]


def rows(n, r, s):
    return [(s * w, r, x, y) for w, (x, y) in zip(weights, n)]


def root(terms):
    # Each axis lies in the acute arc. This bracket just selects a good cut.
    left = R(0)
    right = max((R.atan2(y, x) for w, r, x, y in terms), key=float)
    for _ in range(92):
        m = (left + right) / 2
        dx = R(0)
        for w, r, x, y in terms:
            u = x * m.cos() + y * m.sin()
            v = y * m.cos() - x * m.sin()
            dx += w * (1 - r * r) * u * v / norm(u, r * v)
        if dx > 0:
            left = m
        elif dx < 0:
            right = m
        else:
            break
    return m.mid()


def max_ball(terms):
    # Lower: evaluate the angle. Upper: supporting plane on doubled-angle disk.
    alpha = root(terms)
    X, Y = (2 * alpha).cos(), (2 * alpha).sin()
    score, g, h = R(0), R(0), R(0)
    for w, r, x, y in terms:
        m = (1 - r * r) * (x * x - y * y) / 2
        n = (1 - r * r) * x * y
        val = ((1 + r * r) / 2 + m * X + n * Y).sqrt()
        assert w >= 0 and val > 0
        score += w * val
        g += w * m / (2 * val)
        h += w * n / (2 * val)
    up = score + norm(g, h) - g * X - h * Y
    assert up - score < R("1e-43")
    return score.union(up)


def turn(x, y, alpha, r):
    return x * alpha.cos() + y * alpha.sin(), r * (-x * alpha.sin() + y * alpha.cos())


def pulse(n, r, b, alpha, beta):
    return sum(
        w * norm(*turn(*turn(x, y, alpha, r), beta, b)) for w, (x, y) in zip(weights, n)
    )


def case(p, a, b, c, eta, k, u, v):
    n = direction(c)
    t = a * eta
    xx = weights[0] + weights[1] * c
    yy = weights[1] * n[1][1]
    B = norm(xx, yy)
    C = norm(weights[0] - weights[1] * c, yy)
    P = max_ball(rows(n, t, p) + rows(n, t * b, 1 - p))
    L = max_ball(rows(n, t, p) + [((1 - p) * B, t, xx / B, yy / B)])
    U = (1 - p) * (1 - b) * C + max_ball(
        rows(n, t, p + (1 - p) * b) + [((1 - p) * (1 - b) * (B - C), t, xx / B, yy / B)]
    )
    # Both branches store along k until the beacon. Afterwards turn by -(u-k)
    # or -(v-k) and use optimized readout at the specified terminal event.
    F = p * pulse(n, eta, a, k, u - k) + (1 - p) * pulse(n, eta, a * b, k, v - k)
    A = p * max_ball(rows(n, t, one)) + (1 - p) * max_ball(rows(n, t * b, one))
    show("p a b cos(phi) eta", p, a, b, c, eta)
    show("k u v (rad)", k, u, v)
    show(
        "static exact / blind feasible / blind ceiling / beacon feasible / announced exact",
        P,
        L,
        U,
        F,
        A,
    )
    show("two guarantees, F units", L - P, F - U)
    show("two guarantees, q=.80, percentage points", 20 * (L - P), 20 * (F - U))
    assert P < L < U < F < A
    # The strict beacon ceiling below A is analytic, not a consequence of F<A.


case(*map(R, [".8", ".9", ".001", ".1", ".999", ".224850", ".117362", ".442471"]))
case(*map(R, [".5", ".75", ".001", ".08", ".99", ".338522", ".141732", ".446892"]))
# Two-stage local asymptotics. No optimization over arbitrary Kraus instruments here.
p, a = R(".8"), R(".9")
n = direction(R(".1"))
theta = root(rows(n, a, one))


def slope(alpha):
    return sum(
        w * (1 - a * a) * x * y / norm(x, a * y)
        for w, m in zip(weights, n)
        for x, y in [turn(*m, alpha, one)]
    )


eps = R("1e-24")
assert slope(theta - eps) > 0 and slope(theta + eps) < 0
angle = (theta - eps).union(theta + eps)
g = 1 - a * a
tau, M, Kappa = R(0), R(0), R(0)
for w, m in zip(weights, n):
    x, y = turn(*m, angle, one)
    f = norm(x, a * y)
    tau -= w * a * g * x * y * y * y / f**3
    M += w * (x * x - a * a * y * y) / f
    Kappa += w * g * ((x * x - y * y) / f + g * x * x * y * y / f**3)
h = -2 * p * a * a * tau / g
show("C2, C3", p * (1 - p) * a * a * tau * tau / (2 * Kappa), (1 - p) * h * h / (4 * M))
for j in (2, 3, 4, 5, 6):
    delta = R(10) ** (-j)
    b = 1 - delta
    T = rows(n, a, p) + rows(n, a * b, 1 - p)
    P = max_ball(T)
    ann = p * max_ball(rows(n, a, one)) + (1 - p) * max_ball(rows(n, a * b, one))
    alpha = root(T)
    feas = p * pulse(n, a, one, alpha, R(0)) + (1 - p) * pulse(
        n, a, b, alpha, h * delta / (2 * M)
    )
    assert P < feas < ann
    show(
        f"delta=1e-{j} (ann-P)/delta^2, (trial-P)/delta^3",
        (ann - P) / delta**2,
        (feas - P) / delta**3,
    )
print("All interval comparisons passed.")
