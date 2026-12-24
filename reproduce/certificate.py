"""Certified upper/lower bounds on the entire pulse Gram convex hull.
Uses python-flint 0.9.0. Trial angles (radians) can come from ANY optimizer.
Arb evaluates them as decimal balls and the upper bound is global.
"""

import json
from fractions import Fraction
from pathlib import Path

from flint import arb as R
from flint import ctx

ctx.prec = 256
if not __debug__:
    raise RuntimeError("Run without -O to retain the mathematical checks.")


def principal(x, y, z):
    return (x + z + ((x - z) ** 2 + 4 * y * y).sqrt()) / 2


def certificate(a, b1, b2, p, c, alpha, beta, gamma):
    """Bound two weighted release branches sharing the first contraction a.
    b1, b2 are the two subsequent contractions, p is the early probability,
    and c is the cosine of the signal angle, not a contraction.
    """
    D = [R(0)] * 3
    value = offset = R(0)
    U, V = alpha.cos(), alpha.sin()
    for pr, r, ang in ((p, b1, beta), (1 - p, b2, gamma)):
        B = [R(0)] * 3
        tr = R(0)
        for w, x, y in ((R(2) / 3, R(1), R(0)), (R(1) / 3, c, (1 - c * c).sqrt())):
            z = x * U + y * V
            s = a * (y * U - x * V)
            t = z * ang.cos() + s * ang.sin()
            h = s * ang.cos() - z * ang.sin()
            f = (t * t + r * r * h * h).sqrt()
            assert f > 0
            value += pr * w * f
            k = pr * w / (2 * f)
            tr += k * (z * z + s * s)
            for j, prod in enumerate([x * x, x * y, y * y]):
                B[j] += k * prod
        if r == 1:
            mul = R(1)
        else:
            det = B[0] * B[2] - B[1] ** 2
            gap = (tr * tr - 4 * a * a * det).sqrt()
            assert gap > 0 and det > 0
            # Upper tangent to the largest eigenvalue as a function of trace.
            phi = (tr + gap) / 2
            slope = (1 + tr / gap) / 2
            mul = r * r + (1 - r * r) * slope
            offset += (1 - r * r) * (phi - slope * tr)
        for j in range(3):
            D[j] += mul * B[j]
    # The square-root tangent contributes a constant of half the trial value.
    upper = value / 2 + offset + a * a * (D[0] + D[2]) + (1 - a * a) * principal(*D)
    assert upper - value < R("1e-58") and not upper < value
    return value.union(upper)


def anglemax(r, p, c, b):
    # Exact stationary disk bound for the static score or a single release.
    def slope(t):
        score = dx = dy = R(0)
        for w, x, y in ((R(2) / 3, R(1), R(0)), (R(1) / 3, c, (1 - c * c).sqrt())):
            for q, d in ((p, r), (1 - p, r * b)):
                u, v = (1 - d * d) * (x * x - y * y) / 2, (1 - d * d) * x * y
                f = ((1 + d * d) / 2 + u * (2 * t).cos() + v * (2 * t).sin()).sqrt()
                score += w * q * f
                dx += w * q * u / (2 * f)
                dy += w * q * v / (2 * f)
        return score, dx, dy

    left, right = R(0), c.acos()
    for _ in range(110):
        t = (left + right) / 2
        score, dx, dy = slope(t)
        derivative = dy * (2 * t).cos() - dx * (2 * t).sin()
        if derivative > 0:
            left = t
        elif derivative < 0:
            right = t
        else:
            break
    upper = score + (dx * dx + dy * dy).sqrt() - dx * (2 * t).cos() - dy * (2 * t).sin()
    assert upper - score < R("1e-58") and not upper < score
    return score.union(upper)


def main():
    values = {}
    records = json.loads(Path(__file__).with_name("angles.json").read_text())
    exact = {name: tuple(map(Fraction, params[:5])) for name, *params in records}
    assert len(exact) == len(records) == 13
    assert set(exact) == {
        "base b=" + b
        for b in ["0", ".001", ".3", ".5", ".90", ".95", ".98", ".99", ".999"]
    } | {"blind1", "blind2", "beacon1", "beacon2"}
    for name, *params in records:
        first, r1, r2, prob, cosine = exact[name]
        if name.startswith("base"):
            assert exact[name] == tuple(
                map(Fraction, (".9", "1", name.split("=")[1], ".8", ".1"))
            )
        if name.startswith("beacon"):
            key = "blind" + name.removeprefix("beacon")
            assert exact[key] == (first * r1, 1, r2 / r1, prob, cosine)
            assert r2 / r1 == Fraction(1, 1000)
            reference = {
                "beacon1": (".8", ".999", ".9", ".1"),
                "beacon2": (".5", ".99", ".75", ".08"),
            }
            assert (prob, first, r1, cosine) == tuple(map(Fraction, reference[name]))
        args = list(map(R, params))
        values[name] = certificate(*args)
        a, b1, b2, p, c = args[:5]
        print(name, values[name].str(23))
        if name.startswith("base"):
            P = anglemax(a, p, c, b2)
            ann = p * anglemax(a, R(1), c, R(1)) + (1 - p) * anglemax(
                a * b2, R(1), c, R(1)
            )
            print(
                "   static",
                P.str(19),
                "announced",
                ann.str(19),
                "gap in F",
                (values[name] - P).str(15),
            )
            assert P < values[name] < ann
        if name.startswith("beacon"):
            P = anglemax(a * b1, p, c, b2 / b1)
            blind = values[key]
            ann = p * anglemax(a * b1, R(1), c, R(1)) + (1 - p) * anglemax(
                a * b2, R(1), c, R(1)
            )
            assert P < blind < values[name] < ann
            print("   four values", *(v.str(19) for v in [P, blind, values[name], ann]))
            print(
                "   percentage point increments q=0.8",
                *(
                    v.str(16)
                    for v in [
                        20 * (blind - P),
                        20 * (values[name] - blind),
                        20 * (ann - values[name]),
                    ]
                ),
            )
    print(
        "All global tangent gaps < 1e-58 in F. Physical optimality also requires the analytical reduction."
    )


if __name__ == "__main__":
    main()
