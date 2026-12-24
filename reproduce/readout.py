"""Direct density-matrix reconstruction of the two report orders in Fig. 1.
No Monte Carlo sampling. The input states, latch, noise, and binary readout
are evaluated separately. Theorems are needed for optimality.
"""

from math import sqrt

import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O to retain the mathematical checks.")

I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1.0, -1.0])


def adj(m):
    return m.conj().T


def dephase(r, eta, N):
    return ((1 + eta) * r + (1 - eta) * N @ r @ N) / 2


def report(D, g):
    return np.diag(np.sqrt((1 + g * D * np.array([1, -1])) / 2))


def total(D, v, a, b, order, marker=1.0):
    path = 0.0
    for g in (-1, 1):
        L = report(D, g)
        path += np.trace(L @ ((I + g * Z) / 2) @ adj(L)).real / 2
    N = (X + Y) / sqrt(2)
    val = 0.0
    for J in (X, Y):
        for S in (-1, 1):
            for g in (-1, 1):
                L = report(D, g)
                # For axis-first only J is available when the readout is made.
                # For sign-first the sign may be kept in a classical register.
                unsigned = dephase(J, a, N)
                if order == "sign-first":
                    unsigned = dephase(unsigned, b, N)
                O = unsigned / np.linalg.eigvalsh(unsigned)[1]
                assert np.allclose(O @ O, I)
                for h in (0, 1):
                    rho = (I + h * S * v * J) / 2
                    rho = dephase(rho, marker, Z)
                    sub = L @ rho @ adj(L)
                    sub = dephase(sub, a, N)
                    if order == "sign-first":
                        sub = dephase(sub, b, N)
                    for outcome in (-1, 1):
                        pr = np.trace(((I + outcome * O) / 2) @ sub).real
                        assert pr >= -1.0e-14
                        if int(S * outcome > 0) == h:
                            val += pr / 8
    return path, val


for mode, expected in [
    ("axis-first", 0.671236678313964),
    ("sign-first", 0.6348499165739453),
]:
    q, P = total(0.6, 0.90, 0.90, 7 / 18, mode)
    print(mode, f"path {q:.10f}  detection {P:.10f}")
    assert abs(q - 0.80) < 1.0e-12 and abs(P - expected) < 1.0e-12
    assert abs(total(1, 1, 0.9, 0.4, mode)[1] - 0.5) < 1.0e-12
cells = {}
for central in [0, 1]:
    for external in [0, 1]:
        q, P = total(
            0.4 * central, 0.5, 0.85, 1.0, "axis-first", sqrt(1 - 0.16 * external)
        )
        cells[central, external] = P - 0.5
        print(f"case {central}{external}, detection {P:.10f}")
assert abs(cells[0, 0] * cells[1, 1] - cells[1, 0] * cells[0, 1]) < 1.0e-13
print("All explicit protocols passed.")
