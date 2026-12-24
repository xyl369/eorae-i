"""Numerical checks of the virtual Kraus construction for fixed histories.
Contains no model fits and does not simulate physically observed environment labels.
"""

import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O to retain the mathematical checks.")

from math import cos, pi, prod, sin, sqrt

rng = np.random.default_rng(23122026)
I = np.eye(2, dtype=complex)
Z = np.diag([1.0, -1.0])
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)


def adj(a):
    return a.conj().T


def draw():
    return rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))


def dephase(a, eta):
    return (1 + eta) / 2 * a + (1 - eta) / 2 * Z @ a @ Z


def weight(f, h):
    return np.trace(h @ f @ adj(f)).real / 2


def exercise(K, rates):
    n = len(rates)
    effect = I.copy()
    future = [None] * n
    for j in reversed(range(n)):
        effect = adj(K[j + 1]) @ effect @ K[j + 1]
        future[j] = effect
        effect = dephase(effect, rates[j])
    effect = adj(K[0]) @ effect @ K[0]
    w = np.trace(effect).real / 2
    if w == 0:
        return 0, 0.0, 0.0, 0.0, 0.0
    d = prod(abs(np.linalg.det(k)) for k in K)
    bound = prod(rates) * d / w
    # Quantities in [0,1], allowing an absolute numerical tolerance at rank one.
    excess = bound * bound - prod(rates) ** 2 * np.linalg.det(effect).real / w**2
    Fs = [K[0]]
    for j, eta in enumerate(rates):
        H = future[j]
        p = (1 + eta) / 2
        q = (1 - eta) / 2
        new = []
        for F in Fs:
            a = sqrt(p) * F
            b = sqrt(q) * Z @ F
            wa, wb = weight(a, H), weight(b, H)
            W = wa + wb
            if W < 1.0e-30:
                continue
            if eta == 1:
                t = 0.0
            elif eta == 0:
                t = pi / 4
            else:
                # W_left = wa cos²(t) + wb sin²(t) + wc sin(t) cos(t).
                wc = np.trace(H @ a @ adj(b)).real
                lo, hi = 0.0, pi / 2
                for _ in range(60):
                    t = (lo + hi) / 2
                    c, s = cos(t), sin(t)
                    left = (p * c * c - q * s * s) * W
                    right = eta * (wa * c * c + wb * s * s + wc * c * s)
                    if left >= right:
                        lo = t
                    else:
                        hi = t
            for G in (cos(t) * a + sin(t) * b, -sin(t) * a + cos(t) * b):
                candidate = K[j + 1] @ G
                if np.linalg.norm(candidate) > 1.0e-15:
                    new.append(candidate)
        Fs = new
    weights = [np.linalg.norm(f) ** 2 / 2 for f in Fs]
    detres = (
        sum(abs(abs(np.linalg.det(f)) - bound * wi) for f, wi in zip(Fs, weights)) / w
    )
    worst = 0.0
    for m in (I, X, Y, Z):
        ideal = K[0] @ m @ adj(K[0])
        for k, r in zip(K[1:], rates):
            ideal = k @ dephase(ideal, r) @ adj(k)
        via = sum((f @ m @ adj(f) for f in Fs), np.zeros((2, 2), complex))
        worst = max(worst, np.linalg.norm(via - ideal) / w)
    return len(Fs), abs(sum(weights) / w - 1), detres, worst, max(0, excess)


tests = []
for n in range(1, 8):
    for case in range(32):
        K = []
        for j in range(n + 1):
            k = draw()
            if case % 9 == 0 and j == n // 2:
                k[:, 0] = 0.0
            K.append(k / np.linalg.norm(k, 2))
        rates = rng.random(n)
        if case % 8 == 1:
            rates[:] = 1.0
        elif case % 8 == 2:
            rates[0] = 0.0
        elif case % 8 == 3:
            rates[-1] = 0.0
        elif case % 8 == 4:
            rates[::2] = 1.0
        tests.append(exercise(K, rates))
print("Histories", len(tests), "virtual nonzero leaves", sum(t[0] for t in tests))
errs = np.max(np.asarray(tests)[:, 1:], axis=0)
for name, val in zip(
    (
        "weight",
        "total weighted equal-determinant residual",
        "map residual (Pauli basis)",
        "squared determinant bound excess",
    ),
    errs,
):
    print(name, f"{val:.8g}")
assert max(errs) < 1.0e-11
