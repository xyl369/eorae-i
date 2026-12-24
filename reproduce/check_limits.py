"""Independent numerical check. Run with python3 check_limits.py (mpmath 1.3.0)."""

import csv
from pathlib import Path

from mpmath import mp

mp.dps = 90
if not __debug__:
    raise RuntimeError("Run without -O to retain the mathematical checks.")

R = mp.mpf


def fmt(a):
    return mp.nstr(a, 16)


CASES = [(".8", ".999", ".9", ".1"), (".5", ".99", ".75", ".08")]


def peak(f, seed, scales=None):
    """Find a stationary point and test strict local maximality in slope coordinates."""
    n = len(seed)
    axes = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    scales = scales or (1,) * n

    def grad(*x):
        return tuple(mp.diff(f, x, order) / s for order, s in zip(axes, scales))

    x = tuple(mp.findroot(grad, seed, multidimensional=True, tol=R("1e-68")))
    assert max(map(abs, grad(*x))) < R("1e-60")
    H = mp.matrix(
        [
            [-mp.diff(f, x, tuple(a + b for a, b in zip(u, v))) for v in axes]
            for u in axes
        ]
    )
    assert all(mp.det(H[:i, :i]) > 0 for i in range(1, n + 1))
    return f(*x), x


FIELDS = [
    "case",
    "p",
    "eta",
    "a",
    "cos_phi",
    "delta",
    "F_stat",
    "F_blind",
    "F_cue",
    "F_ann",
    "alpha_blind",
    "beta_blind",
    "alpha_cue",
    "beta_early",
    "beta_late",
    "C3",
    "rho_C2",
    "one_minus_rho_C2",
]


def check(params, case, writer):
    p, eta, a, d = map(R, params)
    late_prob, c = 1 - p, eta * a
    axes = [(R(1), R(0), R(2) / 3), (d, mp.sqrt(1 - d * d), R(1) / 3)]

    # t = tan(alpha), z = tan(beta). Use transverse norm loss.
    def score(t, z, u, v):
        total = 0
        for x, y, w in axes:
            X, Y = x + t * y, u * (y - t * x)
            total += w * mp.sqrt(
                (X * X + Y * Y - (1 - v * v) * (Y - z * X) ** 2 / (1 + z * z))
                / (1 + t * t)
            )
        return total

    def G(t, r):
        return score(t, 0, r, 1)

    K, (t0,) = peak(lambda t: G(t, c), (d,))
    jac = 1 + t0 * t0
    k = -(jac**2) * mp.diff(G, (t0, c), (2, 0))
    tau = jac * mp.diff(G, (t0, c), (1, 1))
    M = sum(
        w
        * ((x + t0 * y) ** 2 - (c * (y - t0 * x)) ** 2)
        / mp.sqrt(jac * ((x + t0 * y) ** 2 + (c * (y - t0 * x)) ** 2))
        for x, y, w in axes
    )
    L = -mp.diff(lambda z: score(t0, z, eta, a), 0, 2)
    mixed = jac * mp.diff(lambda t, z: score(t, z, eta, a), (t0, 0), (1, 1))
    gamma = eta * (1 - a * a) / (1 - c * c)
    assert abs(mixed + gamma * k) < R("1e-60")
    assert abs(L - gamma**2 * k - (1 - a * a) * (1 - eta**2) * M / (1 - c * c)) < R(
        "1e-60"
    )
    rho = gamma**2 * k / L
    assert k > 0 and M > 0 and 0 < rho < 1
    C2 = p * late_prob * c * c * tau**2 / (2 * k)
    C3 = late_prob * (p * c * c * tau / (1 - c * c)) ** 2 / M
    limits = (C3, rho * C2, (1 - rho) * C2)

    def scores(b, wide=False):
        pivot = mp.tan(mp.acos(d) / 5) if wide else t0
        z = pivot / 2 if wide else 0
        S, (ts,) = peak(lambda t: p * G(t, c) + late_prob * G(t, c * b), (pivot,))
        # Cross-check the exact finite-b identity, away from the limiting point.
        hb = mp.diff(lambda z: score(ts, z, c, b), 0)
        ga = (1 + ts * ts) * mp.diff(lambda t: G(t, c * b), ts)
        assert abs(hb - c * (1 - b * b) * ga / (1 - (c * b) ** 2)) < R("1e-60")
        B, (tb, zb) = peak(
            lambda t, z: p * G(t, c) + late_prob * score(t, z, c, b),
            (pivot, z),
            (1, 1 - b * b),
        )
        T, (tc, zc, wc) = peak(
            lambda t, z, w: (
                p * score(t, z, eta, a) + late_prob * score(t, w, eta, a * b)
            ),
            (pivot, -z, z),
        )
        late, _ = peak(lambda t: G(t, c * b), (pivot,))
        A = p * K + late_prob * late
        assert S < B < T < A
        return (S, B, T, A), tuple(map(mp.atan, (tb, zb, tc, zc, wc)))

    print("p eta a cos(phi) =", *params)
    print("b=.001  static blind cue announced =", *map(fmt, scores(R(".001"), True)[0]))
    print("rho =", fmt(rho))
    print("delta    (blind-static)/delta^3  (cue-blind)/delta^2  (ann-cue)/delta^2")
    print("limit   ", "  ".join(fmt(x).ljust(21) for x in limits).rstrip())
    grid = [R(".2"), R(".1")] + [
        R(k) * R(10) ** (-i) for i in range(2, 6) for k in (5, 2, 1)
    ]
    grid += [R(10) ** (-i) for i in (6, 8, 10, 12)]
    for delta in grid:
        (S, B, T, A), angles = scores(1 - delta)
        writer.writerow(
            [
                case,
                *params,
                mp.nstr(delta, 8),
                *[mp.nstr(x, 72) for x in (S, B, T, A, *angles, *limits)],
            ]
        )
        scaled = ((B - S) / delta**3, (T - B) / delta**2, (A - T) / delta**2)
        print(
            mp.nstr(delta, 4).ljust(8),
            "  ".join(fmt(x).ljust(21) for x in scaled).rstrip(),
        )
    err = max(abs(x / y - 1) for x, y in zip(scaled, limits))
    assert err < R("1e-9")
    print("max relative error at delta=1e-12 =", mp.nstr(err, 6))
    print()


if __name__ == "__main__":
    print("90-digit numerical stationary points with negative definite Hessians.")
    print("These checks are not interval bounds or a proof of global optimality.\n")
    path = Path(__file__).with_name("scaling.csv")
    with path.open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(FIELDS)
        for case, params in enumerate(CASES, 1):
            check(params, case, writer)
