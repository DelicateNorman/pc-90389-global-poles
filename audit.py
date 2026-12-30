"""Independent numerical quadrature and stress tests. No symbolic algebra."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_chebyt, eval_legendre, sph_harm_y


def require(cond):
    if not cond:
        raise ArithmeticError("failed numerical diagnostic")


def quadrature():
    t, wt = leggauss(42)
    phi = np.arange(87) * 2 * np.pi / 87
    theta, azimuth = np.meshgrid(np.arccos(t), phi, indexing="ij")
    u = theta.ravel()
    v = azimuth.ravel()
    points = np.array([np.cos(v) * np.sin(u), np.sin(v) * np.sin(u), np.cos(u)])
    weights = np.repeat(wt / 174, 87)
    z = np.exp(1j * v) * np.tan(u / 2)

    def transform(l):
        basis = sph_harm_y(l, np.arange(-l, l + 1)[:, None], u, v)
        return weights * basis.conj()

    return z, points, transform


def complex_kernel():
    z, n, transform = quadrature()
    D = 1 + abs(z) ** 2
    p = np.array([0.0, 0.0, 1.0])
    t = 8
    m = t - 4
    harmonic = np.concatenate([transform(l) for l in range(t + 1, t + 6)])
    worst = 0
    negative = []
    for r in [0.33, 0.7, 1.0, 1.9, 3.4]:
        q = np.array([2 * r, 0, 1 - r * r]) / (1 + r * r)
        u, v = p @ n, q @ n
        real = (2 * (p @ q - u * v) ** 2 - (1 - u * u) * (1 - v * v)) / (
            4 * (1 - u) * (1 - v)
        )
        F = (
            z
            * (r - z.conj())
            * (1 + r * z.conj()) ** 2
            / (z.conj() * (r - z) * (1 + r * r) * D**2)
        )
        require(np.max(abs(F.real - real)) < 1e-9)
        B = z * (r - z.conj()) / (r * r * D)
        X, Y = (1 - u) / (1 - p @ q), (1 - v) / (1 - p @ q)
        require(np.max(abs(abs(B) ** 2 * (1 + r * r) - X * Y)) < 1e-11)
        G = 1 - 0.03 * X * Y
        target = F * (1 - B**m * G)

        def correction(y, r=r):
            return sum(y**i * r ** (1 - i) for i in range(1, m + 1)) / (
                y.conj() * (1 + abs(y) ** 2) ** t * (1 + r * r)
            )

        sp = correction(z)
        sq = correction((r - z) / (1 + r * z)).conj()
        full = target - sp - sq
        err = np.max(abs(harmonic @ full)) / np.max(abs(full))
        worst = max(err, worst)
        negative.extend(
            [np.max(abs(harmonic @ (target - extra))) for extra in (sp, sq)]
        )
    require(worst < 1e-12 and min(negative) > 1e-6)
    print(
        "Five sphere grids, omitted degrees 9 through 13. Max normalized moment below 1e-12"
    )
    print("All ten damaged formulas have a moment above 1e-6")


def projection():
    _, n, transform = quadrature()
    T, j, L = 3, 2, 11
    forbidden = np.concatenate([transform(l) for l in [0, 1, 2, 3, 12, 13, 14]])
    for p in np.eye(3):
        x = p @ n
        Z = eval_chebyt(j, (2 * x + 0.4) / 1.6) / eval_chebyt(j, 1.5)
        P = sum((2 * l + 1) * eval_legendre(l, x) for l in range(T + j + 1, L - j + 1))
        require(np.max(abs(forbidden @ (Z * P))) < 1e-11)
    print("Convolution band tested about three axes")


def graphs():
    rng = np.random.default_rng(305)
    L, N = 128, 768
    H = L * L / N
    ell = L / N
    d, M, c = 0.598, 0.429, 0.612
    fractions = []
    for size in [0, 4, 10, 25, 53, 140, 400, 768]:
        n = rng.standard_normal((N, 3))
        n /= np.linalg.norm(n, axis=1)[:, None]
        for start in range(0, N, max(1, size)):
            n[start : start + size] = n[start] + 0.002 * rng.standard_normal(
                n[start : start + size].shape
            )
        n /= np.linalg.norm(n, axis=1)[:, None]
        A = n @ n.T > np.cos(d * ell)
        np.fill_diagonal(A, False)
        degree = A.sum(axis=0)
        active = np.ones(N, dtype=bool)
        removed = 0
        while np.any(active & (degree < M * H)):
            k = rng.choice(np.where(active & (degree < M * H))[0])
            active[k] = False
            removed += degree[k]
            degree -= A[k]
        require(removed + degree[active].sum() // 2 == A.sum() // 2)
        require(removed <= M * H * (N - active.sum()))
        fractions.append(active.mean())
        # Probe the cap-count argument exactly on directions around core vertices.
        if np.any(active):
            p = n[active]
            n0 = rng.standard_normal(p.shape)
            tangent = n0 - p * (p * n0).sum(axis=1)[:, None]
            tangent /= np.linalg.norm(tangent, axis=1)[:, None]
            points = p * np.cos(c * ell) + tangent * np.sin(c * ell)
            require(
                np.min((points @ p.T >= np.cos((d + c) * ell)).sum(axis=1)) >= M * H
            )
    require(
        min(fractions) == 0
        and max(fractions) == 1
        and any(0 < x < 1 for x in fractions)
    )
    print("Eight arrays of 768 directions, with empty, intermediate and full cores")


if __name__ == "__main__":
    complex_kernel()
    projection()
    graphs()
