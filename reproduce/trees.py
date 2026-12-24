"""Numerical stress tests of the fixed-release theorem with seeded random inputs.
These floating-point checks use no input data from the certificates."""

from math import pi

import numpy as np

if not __debug__:
    raise RuntimeError("run without -O")
rng = np.random.default_rng(20261223)


def norm(x):
    return np.linalg.norm(x, axis=-1)


def trace_norm(a):
    return np.linalg.svd(a, compute_uv=False).sum(axis=-1)


def adj(a):
    return a.conj().swapaxes(-2, -1)


# Common-readout bound. Deliberately allow arbitrary orthogonal polar factors.
maxgap = -np.inf
for case in range(12):
    n, k = 625, 6
    c = [np.zeros(n), np.ones(n), rng.random(n)][case % 3]
    u = rng.normal(size=(n, k, 3))
    u = u / norm(u)[..., None] * np.sqrt(1 - c * c)[:, None, None]
    p = u[:, :, :2]
    beta = rng.normal(size=(n, 2))
    T = rng.normal(size=(n, 3, 2))
    if case // 3 == 1:
        T[:, :, 1] = 2 * T[:, :, 0]
    if case // 3 == 2:
        T[:] = 0
    if case // 3 == 3:
        beta[:] = 0
    # Express p and beta in M=T^T T eigenbasis. Use column norms of T in that basis.
    U = np.linalg.eigh(adj(T) @ T)[1]
    p = p @ U
    beta = (beta[:, None, :] @ U)[:, 0]
    T = T @ U
    prob = rng.dirichlet(np.ones(k), size=n)
    pp = np.where(beta >= 0, 1.0, -1.0) * np.sqrt(np.einsum("nk,nki->ni", prob, p * p))

    def val(t, c=c, beta=beta, T=T):
        # sqrt(c^2 I + p p^T) = c I + pp^T / (sqrt(c^2+|p|^2)+c)
        z = np.hypot(c[:, None], norm(t)) + c[:, None]
        L = (
            np.eye(2) * c[:, None, None, None]
            + (t[..., None] * t[..., None, :]) / np.where(z == 0, 1, z)[..., None, None]
        )
        return (t * beta[:, None, :]).sum(-1) + trace_norm(T[:, None] @ L)

    gap = (prob * val(p)).sum(1) - val(pp[:, None])[:, 0]
    maxgap = max(maxgap, gap.max())
    assert gap.max() < 2e-12
print(
    "common readout: 7500 arrays (including rank-deficient and boundary cases), max lhs - rhs",
    maxgap,
)
# Independent test of physical adaptive instruments via Pauli transfer on states.
I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1]).astype(complex)
axes = np.arange(1024) * pi / 1024
cs = np.stack([np.cos(axes), np.sin(axes)])
N = 0
slacks = []
for it in range(32):
    n = 64
    r = 3 + it % 7
    m = rng.normal(size=(n, r, 2))
    m *= rng.random((n, r, 1)) / norm(m)[..., None]
    weights = rng.dirichlet(np.ones(r), size=n)
    rates = rng.uniform(size=(n, 3))
    if it in (0, 1):
        rates[:] = it
    lam = rates.prod(1)
    inputs = np.stack([Z, X, Y]) / 2
    H = np.broadcast_to(inputs, (n, 1, 3, 2, 2)).copy()
    for j in range(3):
        shape = (n, 1 << j, 4, 2)
        Q = np.linalg.qr(rng.normal(size=shape) + 1j * rng.normal(size=shape))[0]
        K = Q.reshape(n, -1, 2, 1, 2, 2)
        H = (K @ H[:, :, None] @ adj(K)).reshape(n, -1, 3, 2, 2)
        H[:, :, :, [0, 1], [1, 0]] *= rates[:, j, None, None, None]
    D = np.abs(H[:, :, 0].trace(axis1=-2, axis2=-1)).sum(axis=1)
    assert (D <= 1 + 1e-12).all()
    diff = np.einsum("nri,nhixy->nhrxy", m, H[:, :, 1:])
    actual = (np.abs(np.linalg.eigvalsh(diff)).sum((1, 3)) * weights).sum(-1)

    def G(e, m=m, lam=lam, weights=weights):
        x = m @ e
        y = m @ np.stack([-e[1], e[0]])
        return (np.hypot(x, lam[:, None, None] * y) * weights[..., None]).sum(1)

    sampled = G(cs)
    # The sampled maximum is a lower bound on the suggested optimum.
    # Random trees in this run are already below the sampled bound.
    candidate = np.sqrt(np.maximum(0, 1 - D * D)) * sampled.max(-1)
    slacks.extend(candidate - actual)
    # Explicit saturation at the best grid angle for the same signal ensemble.
    v = cs[:, sampled.argmax(1)].T
    major = v[:, 0, None, None] * X + v[:, 1, None, None] * Y
    signal = (m[:, :, 0, None, None] * X + m[:, :, 1, None, None] * Y) / 2
    score = 0
    for g in [-1, 1]:
        K = I * np.sqrt(np.maximum(0, (1 + g * D[:, None, None] * Z.real) / 2))
        post = K[:, None] @ signal @ K[:, None]
        noisy = (1 + lam[:, None, None, None]) * post / 2 + (
            1 - lam[:, None, None, None]
        ) * (major[:, None] @ post @ major[:, None]) / 2
        score += (weights * np.abs(np.linalg.eigvalsh(noisy)).sum(-1)).sum(-1)
    assert np.allclose(score, candidate, atol=3e-13, rtol=0)
    N += n
assert min(slacks) > -2e-12
print(
    "adaptive trees",
    N,
    "directions 3..9, 8 outcomes, min grid-achiever minus tree",
    min(slacks),
)
print("each grid-achiever checked by direct qubit matrices")
for lam in np.linspace(0, 1, 101):
    t = np.arange(3) * pi / 3
    h = axes[:, None] - t
    z = np.hypot(np.cos(h), lam * np.sin(h)).mean(axis=1)
    assert abs(z.max() - (1 + np.sqrt(1 + 3 * lam**2)) / 3) < 2e-13
print("3-axis formula grid passed, 101 values of lambda")
