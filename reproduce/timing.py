"""Outward-rounded bounds for the two-release example. Requires python-flint."""

from flint import arb as R
from flint import ctx

ctx.prec = 160
if not __debug__:
    raise RuntimeError("Run without -O to retain the mathematical checks.")

a = R(9) / 10
p = R(4) / 5
ns = [(R(1), R(0)), (R(1) / 10, R(99).sqrt() / 10)]
weights = [R(2) / 3, R(1) / 3]


def size(v):
    return (v[0] ** 2 + v[1] ** 2).sqrt()


def pair(s):
    return tuple(weights[0] * ns[0][j] + s * weights[1] * ns[1][j] for j in (0, 1))


B, C = map(size, (pair(1), pair(-1)))
plus = tuple(x / B for x in pair(1))


def terms(lam):
    return list(zip(weights, [lam] * 2, ns))


def bound(rows, cut):
    # Tangent plane on the doubled-angle unit disk.
    u = ((2 * R(cut)).cos(), (2 * R(cut)).sin())
    F = g = h = R(0)
    for w, r, (x, y) in rows:
        b = (1 - r * r) / 2
        m, n = b * (x * x - y * y), 2 * b * x * y
        t = ((1 + r * r) / 2 + m * u[0] + n * u[1]).sqrt()
        assert t > 0
        F += w * t
        g += w * m / (2 * t)
        h += w * n / (2 * t)
    return F, F + size((g, h)) - g * u[0] - h * u[1]


base = [(p * w, r, n) for w, r, n in terms(a)]
idle = bound(base + [((1 - p) * w, r, n) for w, r, n in terms(R(0))], "0.36421028")
turn = bound(base + [((1 - p) * B, a, plus)], "0.237100")[0]
ceiling = [
    z + (1 - p) * C for z in bound(base + [((1 - p) * (B - C), a, plus)], "0.13102836")
]
known = [z + (1 - p) * B for z in bound(base, "0.11736167")]
for name, vs in [
    ("passive", idle),
    ("if missed, measure", [turn]),
    ("upper function", ceiling),
    ("announced time", known),
]:
    print(name, *(z.str(14) for z in vs))
assert idle[1] < R(".926892") < R(".927899") < turn
assert turn < ceiling[1] < R(".928754") < R(".928864") < known[0]
print("Certified: passive < feasible <= causal optimum <= ceiling < announced.")
