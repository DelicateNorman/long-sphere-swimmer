"""Finite-sphere diagnostics, not certified error bounds or a limiting calculation."""

from functools import lru_cache
import numpy as np
from scipy.linalg import lu_factor, lu_solve, eigvalsh
from numpy.polynomial.legendre import leggauss, Legendre

A = 1 / 12


def fields(d, L, t):
    # d is the signed center offset target minus source, in spacing units.
    # r, z, s are relative to the source center, in sphere radii.
    s = np.sqrt(1 - t * t)
    z = d / A + t
    r = np.sqrt(s**2 + z**2)
    c = z / r
    cos = (s * s + t * z) / r
    sin = s * (t - z) / r
    radial = []
    tangent = []
    for j in range(1, L + 1):
        P = Legendre.basis(j)
        for k in (2 - j, -j):
            speed = r ** (k - 2)
            ur = j * (j + 1) * P(c) * speed
            ut = -k * s / r * P.deriv()(c) * speed
            # e_theta=(cos theta,-sin theta); sin=sin(source-target)
            radial.append(cos * ur - sin * ut)
            tangent.append(sin * ur + cos * ut)
    return np.stack([radial, tangent])


@lru_cache(None)
def test(L, Q):
    t, w = leggauss(Q)
    projs = []
    for j in range(1, L + 1):
        P = Legendre.basis(j)
        z = w * (2 * j + 1) / 2
        projs.extend([z * P(t), -z * np.sqrt(1 - t * t) * P.deriv()(t) / (j * (j + 1))])
    return t, np.array(projs)


@lru_cache(None)
def block(d, L, Q):
    if d == 0:
        s = np.zeros((2 * L, 2 * L))
        for j in range(1, L + 1):
            s[2 * j - 2 : 2 * j, 2 * j - 2 : 2 * j] = [[j * (j + 1)] * 2, [2 - j, -j]]
        return s
    t, P = test(L, Q)
    ur, ut = fields(d, L, t)
    b = np.empty((2 * L, 2 * L), dtype=ur.dtype)
    b[::2] = P[::2] @ ur.T
    b[1::2] = P[1::2] @ ut.T
    return b


def finish(R, C):
    n = len(R)
    dr = R.sum()
    Y = np.eye(n)[:, :-1] - np.outer(np.ones(n), R.sum(axis=0)[:-1] / dr)
    W = Y.T @ C @ Y / dr
    G = Y.T @ R @ Y
    assert abs(R - R.T).max() < 2e-10
    return eigvalsh(1j * (W - W.T) / 2, (G + G.T) / 2)[-1]


def pair(n, fix=False):
    d = np.subtract.outer(np.arange(n), np.arange(n))
    r = abs(d) + np.eye(n)
    M = 1.5 * A / r - (A / r) ** 3
    np.fill_diagonal(M, 1.0)
    c = 15 / 4 * A**4
    if fix:
        M -= np.diag(c * ((1 - np.eye(n)) / r**4).sum(axis=1))
    R = np.linalg.inv(M)
    u = R.sum(axis=0)
    off = (-1.5 * A / r**2 + 3 * A**3 / r**4) * np.sign(d)
    # i,j entry multiplies (x_i-x_j) in 1^T R M'[x].
    V = u[:, None] * off
    B = V - np.diag(V.sum(axis=0))
    if fix:
        F = u[:, None] * 4 * c * np.sign(d) / r**5
        B += np.diag(F.sum(axis=1)) - F.T
    return finish(R, B @ R)


def stokes(n, L, Q=36, slip=False):
    w = 2 * L
    idx = np.subtract.outer(np.arange(n), np.arange(n))

    def assemble(d):
        return np.array([block(k + d, L, Q) for k in range(1 - n, n)])[idx + n - 1]

    shape = (n * w, n * w)
    mat = assemble(0).transpose(0, 2, 1, 3).reshape(shape)
    B = np.zeros((n * w, n))
    B[::w] = B[1::w] = np.eye(n)
    f = np.zeros(n * w)
    f[::w] = 4 / 3
    lu = lu_factor(mat)
    X = lu_solve(lu, B)
    R = 4 / 3 * X[::w]
    ell = lu_solve(lu, f, trans=1).reshape(n, w)
    eps = 1.0e-22
    prime = assemble(1j * eps).imag / eps
    prime[np.arange(n), np.arange(n)] = 0.0
    K = np.einsum("ia,ijab->ijb", ell, prime)
    # Target and source move in opposite directions in the difference.
    C = K.reshape(n, -1) @ X - np.einsum(
        "jb,jbk->jk", K.sum(axis=0), X.reshape(n, w, n)
    )
    eta = finish(R, C)
    if not slip:
        return eta
    return eta, boundary(n, L, X)


def boundary(n, L, X):
    # Largest sampled component error over all unit coordinate translations.
    t = np.linspace(-1.0, 1.0, 33)
    ev = np.array([fields(d, L, t) for d in range(1 - n, n)])
    offsets = np.subtract.outer(np.arange(n), np.arange(n))
    values = ev[offsets + n - 1].transpose(0, 2, 4, 1, 3).reshape(-1, 2 * n * L) @ X
    exact = (
        np.eye(n)[:, None, None, :]
        * np.stack([t, -np.sqrt(1 - t * t)])[None, :, :, None]
    )
    return np.max(abs(values.reshape(exact.shape) - exact))


def independent(n, L, h):
    # Real displacements in arm coordinates. Reassemble and solve at
    # each position instead of differentiating the reference blocks.
    arms = np.tri(n, n - 1, -1)
    unit = np.ones(n)

    def resistance(y):
        z = np.arange(n) + arms @ y
        if L:
            B = np.kron(np.eye(n), np.r_[1.0, 1.0, np.zeros(2 * L - 2)][:, None])
            m = np.block([[block(x - w, L, 52) for w in z] for x in z])
            return 4 / 3 * np.linalg.solve(m, B)[:: 2 * L]
        r = abs(np.subtract.outer(z, z)) + np.eye(n)
        M = 1.5 * A / r - (A / r) ** 3
        for j in range(n):
            M[j, j] = 1 - 15 / 4 * sum((A / r[j, k]) ** 4 for k in range(n) if j != k)
        return np.linalg.inv(M)

    def connection(y):
        R = resistance(y)
        return -(unit @ R @ arms) / R.sum()

    ref = np.zeros(n - 1)
    velocities = arms + connection(ref)[None, :]
    metric = velocities.T @ resistance(ref) @ velocities
    diff = np.array(
        [(connection(h * v) - connection(-h * v)) / (2 * h) for v in np.eye(n - 1)]
    )
    return eigvalsh(0.5j * (diff - diff.T), metric)[-1]


def main():
    from pathlib import Path
    import json

    if not __debug__:
        raise RuntimeError("enable assertions")
    for n, model, lo, hi, den in json.loads(
        Path(__file__).with_name("brackets.json").read_text()
    ):
        if model == "RPY":
            assert lo < den * pair(n) < hi
    print("RPY: six finite checks inside the supplied intervals")
    for n in [3, 6]:
        for L in [0, 3, 5]:
            v = stokes(n, L) if L else pair(n, True)
            errors = [abs(independent(n, L, h) / v - 1) for h in [2e-4, 1e-4]]
            assert errors[1] < 1.2e-8 and errors[0] > 3.8 * errors[1]
            print("arm derivative test", n, L, "%.3g %.3g" % tuple(errors))
    print("n L corrected/RPY truncated/RPY sampled boundary residual")
    for n in [24, 48, 96, 192]:
        base = pair(n)
        fixed = pair(n, True) / base
        last = None
        for L in [2, 4, 6, 8] if n <= 96 else [4, 6]:
            v, s = stokes(n, L, slip=True)
            if last is not None:
                assert s < last[1] / 50
                if L >= 6:
                    assert abs(v - last[0]) < base * 3.0e-8
            print(n, L, "%.10f %.12f %.3g" % (fixed, v / base, s))
            last = v, s
    assert abs(stokes(24, 6, 52) - stokes(24, 6, 36)) < 1e-12
    print("quadrature comparison passed at n=24, L=6")


if __name__ == "__main__":
    main()
