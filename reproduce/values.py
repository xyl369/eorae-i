"""Closed-form scores, illustrative confidence margins and exact layout enumeration."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import cos, hypot, log, pi, sin, sqrt

if not __debug__:
    raise RuntimeError("Run without -O to retain the mathematical checks.")

q = 0.8


def A(q):
    return sqrt(1 - (2 * q - 1) ** 2)


def f(r):
    return sqrt((1 + r * r) / 2)


def score(r, q=0.8, v=0.90):
    return 0.5 + A(q) * v * f(r) / 4


for r in (0.90, 0.35, 0):
    print("two axes", r, score(r))
print("order gap in percentage points", 100 * (score(0.9) - score(0.35)))
for n in (2, 3, 4, 5, 8, 11, 16, 32):
    for r in (0.0, 0.1, 0.5, 0.95, 1.0):

        def g(t, n=n, r=r):
            return (
                sum(
                    hypot(cos(t - j * pi / n), r * sin(t - j * pi / n))
                    for j in range(n)
                )
                / n
            )

        alpha = 0 if n % 2 else pi / (2 * n)
        assert g(alpha) >= max(g(i * pi / 2001) for i in range(2001)) - 1.0e-13
        if r == 0:
            assert abs(g(alpha) - 1 / (n * sin(pi / (2 * n)))) < 1e-13
        if n == 3:
            assert abs(g(alpha) - (1 + sqrt(1 + 3 * r * r)) / 3) < 1.0e-13
print("trine", 0.5 + 0.8 * (1 + sqrt(1 + 0.75)) / 12, "classical", 0.5 + 0.8 / 6)
print(
    "independent witness and path test",
    *[0.5 + (f(0.85) / 8) * sqrt(0.84) ** n for n in (0, 1, 2)],
)
S = range(7)
pairs = frozenset(combinations(S, 2))
trips = {r: frozenset(combinations(r, 2)) for r in combinations(S, 3)}


def designs(todo, selected):
    if not todo:
        yield frozenset(selected)
        return
    pair = min(todo)
    for t, ps in trips.items():
        if pair in ps and ps <= todo:
            yield from designs(todo - ps, selected + [t])


ls = list(designs(pairs, []))
assert len(ls) == 30
for j in ls:
    assert Counter(len(j & l) for l in ls) == {0: 8, 1: 14, 3: 7, 7: 1}
    rec = [F(21 + len(j & l), 28) for l in ls]
    assert sum(rec) / 30 == F(4, 5) and min(rec) == F(3, 4) and max(rec) == 1
    allowed = set(trips) - j
    for sites in combinations(S, 1):
        assert sum(set(sites) <= set(t) for t in allowed) == 12
    for sites in pairs:
        assert sum(set(sites) <= set(t) for t in allowed) == 4
print("exact cover: 30 layouts, 900 ordered pairs")
for q in (0.5, 0.8, 0.85, 0.875, 0.9):
    D = 2 * q - 1
    print(
        "seven",
        q,
        *[
            round(0.5 + k * sqrt(max(0, s * s - D * D)) / 4, 9)
            if s >= D
            else "infeasible"
            for s, k in [(0.75, 1), (0.8, 1), (1, 1 / sqrt(2)), (1, 1)]
        ],
    )
print("crossing", 0.5 + sqrt(0.28) / 2)
n = 50000
e = sqrt(log(2 / 0.05) / (2 * n))
lower = score(0.90) - e
ceiling = score(0.36, 0.8 - e, 1.0)
print("illustrative bounds", e, 0.8 - e, lower, ceiling)
assert lower > ceiling
print("All checks passed.")
