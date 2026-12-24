"""A local metric at a cut, conditional on the scalar source and Einstein balance."""

import numpy as np
from scipy.optimize import brentq

ETA = np.diag([-1.0, 1.0, 1.0])


def frame(n):
    n = n / np.linalg.norm(n)
    x = np.eye(3)[np.argmin(abs(n))]
    x = x - n * (x @ n)
    x = x / np.linalg.norm(x)
    return np.array([x, np.cross(n, x)])


def profile(wave, u):
    """Dipole vector and trace-free quadrupole with derivative in wall time."""
    q = np.array(wave["roots"])
    a, b = wave["value"], wave["rate"]
    c, s = np.cos(q * u), np.sin(q * u)
    return [
        v * cs + w * (sn / k) for v, w, k, cs, sn in zip(a, b, q, c, s, strict=True)
    ], [-v * (k * sn) + w * cs for v, w, k, cs, sn in zip(a, b, q, c, s, strict=True)]


def field(wave, u, n):
    (d, Q), (D, R) = profile(wave, u)
    a, b = d @ n, n @ Q @ n
    value = a + b
    time = D @ n + n @ R @ n
    accel = -np.dot(np.square(wave["roots"]), [a, b])
    grad = d + 2 * Q @ n
    grad = grad - (n @ grad) * n
    return dict(
        f=value,
        ft=time,
        ftt=accel,
        grad=grad,
        grad_t=D + 2 * R @ n,
        hess=2 * Q - (a + 2 * b) * np.eye(3),
        box=-accel - 2 * a - 6 * b,
    )


def equation(A, C, B2, f, beta, g):
    H = -A + 2 * C
    v = f["f"]
    w = (-beta - (H - 2) / 3) * v
    U = (
        w * w / 2
        - (f["grad"] @ f["grad"] - f["ft"] ** 2) / 6
        + v * (H * w + f["box"]) / 3
    )
    return (1 - g * v * v / 6) * (C * C - 2 * A * C + B2 - 1) - g * U


def point(wave, n, g):
    """Use K_tt=A, K_ti=B_i=0, K_ij=C delta_ij, C=1 at the selected cut."""
    f = field(wave, 0.0, n)
    beta = wave["beta"]
    x = f["f"]
    F = 1 - g * x * x / 6
    if F <= 0.9:
        raise ValueError("weak branch")

    def constraint(A, C=1.0, u=0.0, pos=n):
        return equation(A, C, 0.0, field(wave, u, pos), beta, g)

    A = brentq(constraint, -0.1, 0.1, xtol=1.0e-15)
    if abs(A) >= 0.1:
        raise ValueError("large wall acceleration")
    E = frame(n)
    step = 1.0e-20
    z = 1j * step
    derivative = constraint(A + z).imag / step
    if derivative >= -1:
        raise ValueError("implicit branch")
    # Implicit derivatives of the normal-normal equation, at B=0.
    At, Ac = -np.array([constraint(A, u=z).imag, constraint(A, 1 + z).imag]) / (
        step * derivative
    )
    As = -np.array([constraint(A, pos=n + z * e).imag for e in E]) / (step * derivative)
    # Momentum equations. The time derivative of A includes Ac * Ct.
    w = (A / 3 - beta) * x
    h = g / F
    rhs = (w - A * x) * f["ft"] / 3 - x * x * At / 9
    divisor = -2 + h * x * x * (Ac - 2) / 9
    if divisor >= -1:
        raise ValueError("singular momentum equations")
    Ct = h * rhs / divisor
    At += Ac * Ct
    Bt = As - h * ((w + x) * (E @ f["grad"]) / 3 - x * x * As / 9)
    K = np.diag([A, 1.0, 1.0])
    dK = np.zeros((3, 3, 3))
    dK[0] = np.diag([At, Ct, Ct])
    dK[0, 0, 1:] = dK[0, 1:, 0] = Bt
    dK[1:, 0, 0] = As
    df = np.r_[f["ft"], E @ f["grad"]]
    fd = np.r_[df, w]
    gradient_w = (A / 3 - beta) * df + x * np.r_[At - 2 * Ct, As] / 3
    hessian = np.zeros((4, 4))
    hessian[0, 0] = f["ftt"]
    hessian[1:3, 1:3] = E @ f["hess"] @ E.T
    hessian[0, 1:3] = hessian[1:3, 0] = E @ f["grad_t"]
    hessian[:3, :3] += K * w
    hessian[3, :3] = hessian[:3, 3] = gradient_w - K @ ETA @ df
    hessian[3, 3] = -f["box"] - (2 - A) * w
    metric = np.diag([-1.0, 1.0, 1.0, 1.0])
    U = 2 * np.outer(fd, fd) / 3 - metric * (fd @ metric @ fd) / 6 - x * hessian / 3
    primed = np.diag([0.0, 1.0, 1.0]) - (2 - A) * K + 2 * K @ ETA @ K - h * U[:3, :3]
    # Keep the coordinate derivatives as the data for an independent curvature check.
    partial = hessian.copy()
    partial[:3, :3] -= K * w
    partial[3, :3] = partial[:3, 3] = gradient_w
    return dict(
        K=K,
        dK=dK,
        normal_K=primed,
        phi=x,
        partial=fd,
        second=partial,
        F=F,
        source=h * U,
        implicit=derivative,
        momentum=divisor,
    )


def ricci(row):
    """Differentiate the coordinate metric directly in angular normal coordinates."""
    h = np.diag([-1.0, 1.0, 1.0, 1.0])
    first = np.zeros((4, 4, 4))
    first[3, :3, :3] = 2 * row["K"]
    second = np.zeros((4, 4, 4, 4))
    second[3, 3, :3, :3] = 2 * row["normal_K"]
    second[:3, 3, :3, :3] = second[3, :3, :3, :3] = 2 * row["dK"]
    # h_ij = delta_ij - (delta_ij |x|^2 - x_i x_j)/3 to second order.
    for i, j, k, m in np.ndindex(2, 2, 2, 2):
        second[k + 1, m + 1, i + 1, j + 1] = (
            (i == k) * (j == m) + (j == k) * (i == m) - 2 * (i == j) * (k == m)
        ) / 3

    def down(d):
        return (d.transpose(2, 0, 1) + d.transpose(2, 1, 0) - d) / 2

    conn = np.einsum("il,ljk->ijk", h, down(first))
    dconn = np.array(
        [
            np.einsum("il,ljk->ijk", h, down(b)) - np.einsum("il,ljk->ijk", h @ a, conn)
            for a, b in zip(first, second, strict=True)
        ]
    )
    R = (
        np.einsum("aabc->bc", dconn)
        - np.einsum("caba->bc", dconn)
        + np.einsum("aad,dbc->bc", conn, conn)
        - np.einsum("acd,dba->bc", conn, conn)
    )
    f = row["phi"]
    df = row["partial"]
    dd = row["second"] - np.einsum("aij,a->ij", conn, df)
    scalar = np.trace(h @ R)
    G = R - h * scalar / 2
    square = 2 * f * dd + 2 * np.outer(df, df)
    tensor = (
        np.outer(df, df)
        - h * (df @ h @ df) / 2
        + (G * f * f - square + h * np.trace(h @ square)) / 6
    )
    return R, G, tensor, np.trace(h @ dd) - scalar * f / 6


def check(row, g):
    R, G, T, free = ricci(row)
    err = max(abs(G - g * T).max(), abs(R - row["source"]).max(), abs(free))
    if err > 1.0e-9:
        raise ArithmeticError("unbalanced geometry")
    x, y = R[1:3, 1:3]
    return dict(
        error=float(err),
        wall_acceleration=float(-row["K"][0, 0]),
        F=float(row["F"]),
        ricci=R.tolist(),
        directional=[x[0] - y[1], x[1] + y[0]],
    )
