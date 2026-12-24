"""Generate trial angles for the interval certificate. Redirect stdout to angles.json.
Each row gives a label, initial contraction, branch contractions, early probability,
signal-angle cosine, common initial angle and two rotations (radians).
"""

import json

import mpmath as mp

if not __debug__:
    raise RuntimeError("Run without -O to retain the mathematical checks.")

mp.mp.dps = 60
r = mp.mpf
data = []


def make(name, a, bs, p, c, guess):
    a, p, c = map(r, (a, p, c))
    bs = list(map(r, bs))

    def equations(*z):
        alpha = z[0]
        idx = 0
        eq = [0]
        for q, b in zip((p, 1 - p), bs):
            if b != 1:
                idx += 1
                t = z[idx]
            else:
                t = mp.mpf(0)
            s = mp.sin(t)
            h = mp.cos(t)
            g = 0
            for weight, phi in [(r(2) / 3, 0), (r(1) / 3, mp.acos(c))]:
                x = mp.cos(phi - alpha)
                y = a * mp.sin(phi - alpha)
                u, v = x * h + y * s, -x * s + y * h
                width = mp.sqrt(u**2 + (b * v) ** 2)
                eq[0] += (
                    q
                    * weight
                    * (
                        u * (y / a * h - a * x * s)
                        + b * b * v * (-y / a * s - a * x * h)
                    )
                    / width
                )
                g += weight * u * v / width
            if b != 1:
                eq.append(g)
        return eq

    sol = list(mp.findroot(equations, tuple(guess), tol=mp.mpf("1e-52")))
    if bs[0] == 1:
        sol.insert(1, r(0))
    data.append([name, *[mp.nstr(u, 40) for u in [a, *bs, p, c, *sol]]])


for b, alpha, beta in [
    ("0", 0.237, 0.185),
    (".001", 0.237, 0.185),
    (".3", 0.216, 0.1665),
    (".5", 0.181, 0.125),
    (".90", 0.123, 0.0156),
    (".95", 0.12, 0.007),
    (".98", 0.118, 0.0028),
    (".99", 0.1178, 0.0014),
    (".999", 0.1174, 0.000136),
]:
    make("base b=" + b, ".9", ["1", b], ".8", ".1", [alpha, beta])
for j, (p, a, b, c, eta, guess) in enumerate(
    [
        (".8", ".9", ".001", ".1", ".999", [0.225, -0.107, 0.217]),
        (".5", ".75", ".001", ".08", ".99", [0.338, -0.19, 0.11]),
    ],
    1,
):
    make(
        "blind" + str(j),
        r(eta) * r(a),
        [1, b],
        p,
        c,
        [0.237, 0.185] if j == 1 else [0.362, 0.07],
    )
    make("beacon" + str(j), eta, [a, r(a) * r(b)], p, c, guess)
print(json.dumps(data, indent=1))
