"""Rational scalar certificates and exact polynomial checks for PC-90389."""

from fractions import Fraction as Q
from math import comb, factorial, isqrt

import sympy as sp


def require(condition):
    if not condition:
        raise ArithmeticError("failed certificate check")


def sqrt_upper(x):
    unit = 10**18
    root = Q(isqrt(x.numerator * unit**2 // x.denominator) + 1, unit)
    require(root * root >= x)
    return root


def log_bounds(x):
    require(x >= 1)
    r = (x - 1) / (x + 1)
    n = 90
    s = sum(2 * r ** (2 * k + 1) / (2 * k + 1) for k in range(n))
    return s, s + 2 * r ** (2 * n + 1) / ((2 * n + 1) * (1 - r * r))


def bounds():
    d, a, b, c, t, h, mu, M, E, g, w, u, v, rho = map(
        Q,
        [
            ".598",
            ".145",
            ".531",
            ".612",
            ".418",
            ".114",
            ".0363",
            ".429",
            ".06052",
            ".45",
            ".365",
            ".052",
            ".208",
            ".1615",
        ],
    )
    e_lower = sum(Q(1, factorial(k)) for k in range(24))
    C = 2 * mu / (e_lower * d)
    budget = C * (1 / rho + log_bounds(1 + 1 / rho)[1])
    require(budget < w and max(w + u, 2 * v) < t)
    print("Budget W upper estimate %.10f" % budget)
    print("Combined degree fraction %.10f" % max(w + u, 2 * v))
    area = (c + d) ** 2 / 4
    rank = (1 - h) ** 2 - (t + h) ** 2
    require(area == Q(".366025") and rank == Q(".501972"))
    require(rank - M - 2 * mu == Q(".000372"))
    require(rank * (1 - area / M) - 2 * mu > Q(".001"))
    print(
        "Dimension margins %.10f %.10f"
        % (rank - M - 2 * mu, rank * (1 - area / M) - 2 * mu)
    )
    J1 = mu * log_bounds(1 / (rho * (1 + rho)))[0]
    J2 = mu * log_bounds(u * v / C**2)[0]
    require(J1 > Q(".06074") and J2 > Q(".06136"))
    overlap = (
        g * c
        - a * (sqrt_upper(t * t + g * g) - t)
        - b * (sqrt_upper(h * h + g * g) - h)
    )
    worst = min(J1, J2, overlap, t * a, h * b)
    require(worst > E > Q(".0605"))
    print("Lower estimates W, mixed %.10f %.10f" % (J1, J2))
    print(
        "Lower estimates overlap, shallow, deep %.10f %.10f %.10f"
        % (overlap, t * a, h * b)
    )
    # A too-small cutoff loses rank at a full core. Testing only lambda=0 misses this.
    bad = Q(".4")
    require(rank - bad - 2 * mu > 0 and rank * (1 - area / bad) - 2 * mu < 0)
    require(w + u + Q(".001") >= t and t * a < Q(".0607") and h * b < Q(".0606"))
    print("Rejected bad full-core, excessive degree and excessive decay parameters")


def jacobi():
    x, z = sp.symbols("x z")
    for j in range(1, 10):
        for k in range(1, 8):
            y = sum(
                comb(j + k, k + i)
                * comb(j, i)
                * ((x - 1) / 2) ** i
                * ((x + 1) / 2) ** (j - i)
                for i in range(j + 1)
            ).expand()
            require(y == sp.jacobi(j, k, 0, x).expand())
            ode = (
                (1 - x**2) * y.diff(x, 2)
                - (k + (k + 2) * x) * y.diff(x)
                + j * (j + k + 1) * y
            )
            require(ode.expand() == 0)
            require(
                y.subs(x, 2 * z + 1).expand()
                == sum(
                    comb(j + k, j - i) * comb(j + k + i, i) * z**i for i in range(j + 1)
                )
            )
    print("Jacobi sum, translated coefficients and ODE checked for 63 cases")


def residues():
    z, b, r = sp.symbols("z b r")
    D = 1 + z * b

    def F(z, b):
        return (
            z
            * (r - b)
            * (1 + r * b) ** 2
            / (b * (r - z) * (1 + r**2) * (1 + z * b) ** 2)
        )

    def B(z, b):
        return z * (r - b) / (r * r * (1 + z * b))

    q = (r - z) / (1 + r * z)
    qb = (r - b) / (1 + r * b)
    for f in (F, B):
        require((f(qb, q) - f(z, b)).cancel() == 0)
    X = z * b * (1 + r**2) / (D * r * r)
    Y = (r - z) * (r - b) / (D * r * r)
    require((B(z, b) * B(b, z) * (1 + r**2) - X * Y).cancel() == 0)
    X0, Y0 = sp.symbols("X0 Y0")

    def U(x):
        return 1 - 2 * x

    def V(x):
        return 1 + x + x**2

    def W(x):
        return 1 - 17 * x + 3 * x**2 + x**3

    G = (
        W(X0) * (1 - U(Y0)) + V(X0) * (U(Y0) - V(Y0)) + U(X0) * (V(Y0) - W(Y0)) + W(Y0)
    ).expand()
    require(G.subs(X0, 0) == 1 and G.subs(Y0, 0) == 1)
    a = sp.Poly(G, X0, Y0)
    order = a.total_degree()
    for R in (sp.Rational(2, 3), sp.Rational(7, 4)):
        for m in range(1, 5):
            T = m + order + 2
            # Direct common numerator, including both pole corrections.
            GX = (D**order * G.subs({X0: X, Y0: Y}).subs(r, R)).cancel()
            P = (
                z
                * (R - b)
                * (1 + R * b) ** 2
                * (D ** (T - 2) - (z * (R - b) / R**2) ** m * GX)
            )
            for i in range(1, m + 1):
                A = R ** (1 - i) * z**i * (R - z)
                C = (
                    R ** (1 - i)
                    * b
                    * (R - b) ** i
                    * (1 + R * z) ** (T + 1)
                    * (1 + R * b) ** (T - i)
                    / (1 + R**2) ** T
                )
                P = P - A - C
            quotient, remainder = sp.div(P.expand(), b * (R - z), z, b, domain=sp.QQ)
            require(remainder == 0)
            require(sp.degree(quotient, z) <= T and sp.degree(quotient, b) <= T)
            require((P + A).subs(b, 0).expand() != 0)
            require((P + C).subs(z, R).expand() != 0)
    print("Symbolic pole interchange and chordal product exact")
    print(
        "Eight bidegree divisions passed, 16 omitted-endpoint tests failed as intended"
    )


if __name__ == "__main__":
    bounds()
    jacobi()
    residues()
