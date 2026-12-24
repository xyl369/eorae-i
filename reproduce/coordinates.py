"""Numerical checks of the local identities and experimental design, not proofs."""
import math
import numpy as np

rng = np.random.default_rng(812774)
sigma = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
I = np.eye(2)


def power(M, s):
    vals, axes = np.linalg.eigh(M)
    assert min(vals) > 0
    return (axes * vals**s) @ axes.conj().T


def coords(rho, vec):
    v = np.einsum("kij,ji->k", sigma, rho).real
    t = np.trace(vec, axis1=1, axis2=2).real
    X = np.einsum("kij,nji->kn", sigma, vec).real
    C = np.eye(3) - np.outer(v, v)
    return v, t, C, power(C, -0.5) @ (X - np.outer(v, t))


for _ in range(512):
    v = rng.normal(size=3)
    v *= rng.uniform(0.01, 0.95) / np.linalg.norm(v)
    rho = (I + np.einsum("k,kij->ij", v, sigma)) / 2
    Y = rng.normal(size=(2, 2, 2)) + 1j * rng.normal(size=(2, 2, 2))
    Y = (Y + Y.conj().transpose(0, 2, 1)) / 2
    v, t, C, W = coords(rho, Y)
    root = power(C, 0.5)
    Z = np.zeros(3)
    budget = 0.0
    matrices = rng.normal(size=(6, 2)) + 1j * rng.normal(size=(6, 2))
    Q, _ = np.linalg.qr(matrices)
    for K in Q.reshape(3, 2, 2):
        Kd = K.conj().T
        E = Kd @ K
        w = np.trace(E).real / 2
        n = np.einsum("kij,ji->k", sigma, E).real / (2 * w)
        p = np.trace(K @ rho @ Kd).real
        z = root @ n / (1 + n @ v)
        xi = abs(np.linalg.det(K)) / p
        Z += p * z
        budget += p * (z @ z + xi**2)
        v1, t1, C1, W1 = coords(K @ rho @ Kd / p, K @ Y @ Kd / p)
        assert np.allclose(t1, t + W.T @ z, atol=1e-10, rtol=1e-10)
        assert np.allclose(W1.T @ W1, xi**2 * W.T @ W, atol=1e-9, rtol=1e-9)
    assert np.linalg.norm(Z) < 1e-10 and abs(1 - budget) < 1e-10
    for s in (0, rng.random(), 1):
        D = np.diag([s, s, 1])
        C2 = np.eye(3) - np.outer(D @ v, D @ v)
        L = power(C2, -0.5) @ D @ root
        singular = np.linalg.svd(L, compute_uv=False)
        assert singular[0] <= 1 + 1e-10 and singular[1] <= s + 1e-10
print("512 random references, 1536 Kraus outcomes, 1536 dephasing tests passed.")
print("Local trace and centered Gram updates, trace budget, singular-value bounds.")

q, a, v = 0.8, 0.9, 0.9
N, alpha = 100000, 0.05


def prob(s, q, v):
    return 0.5 + (1 - (2 * q - 1) ** 2)**0.5 * v * ((1 + s*s)/2)**0.5 / 4


epsilon = (2 * math.log(2 / alpha) / N)**0.5
def lower(x, y):
    return min(1., max(.5, .5+x-epsilon)), min(1., max(0., .5+y-epsilon))


assert lower(1, 0)[0] == 1.
assert lower(-1, 0)[0] == .5
assert lower(0, -1)[1] == 0.
assert lower(0, 1)[1] == 1.
qL, PL = lower(q - .5, prob(a, q, v) - .5)
ceiling = prob(0.36, qL, 1)
assert PL > ceiling
print("Independent fair trial-type coins, classical memory allowed.")
print("Design means only, no measurements, no power calculation.")
print(f"N={N}, alpha={alpha}, q_L={qL:.9f}, P_L={PL:.9f}, ceiling={ceiling:.9f}")
for t in (0.0, 0.1, 0.3, 0.7, 1.5, 3.0):
    P = prob(math.exp(-t), q, v)
    y = math.log(32*(P-.5)**2/((1-(2*q-1)**2)*v*v) - 1)
    assert abs(y + 2*t) < 1e-10
print("Logarithmic scan identity checked at six times.")

