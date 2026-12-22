"""Complete an ordered face of ideal sign slopes by inner cell turns.

Only the three slopes and the labelled incidence enter here. See EXTENSION.md
for the domain. Numerical tolerances check a calculation on the exact law.
"""
import numpy as np


def _check(a, b, reason):
    if not np.allclose(a, b, rtol=1e-7, atol=1e-7):
        raise ValueError(reason)


def _basis(slopes):
    # -Tr_24(A B)/10 is Euclidean on the compact algebra in any sign basis.
    basis = []
    pending = list(slopes)
    for y in pending:
        for _ in range(2):
            for x in basis:
                y = y + (np.trace(x @ y) / 10) * x
        square = -np.trace(y @ y) / 10
        if abs(square) < 1e-12:
            continue
        if square < 0 or len(basis) == 12:
            raise ValueError("unexpected Lie closure")
        y = y / np.sqrt(square)
        basis.append(y)
        pending.extend(x @ y - y @ x for x in slopes)
    if len(basis) != 12:
        raise ValueError("three slopes do not generate twelve directions")
    return np.array(basis)


def _split(slopes, basis):
    """Split the ideals and restrict to the positive central eigenspace."""
    def casimir(y):
        total = 0.
        for x in basis:
            z = y @ x - x @ y
            total = total + x @ z - z @ x
        return total

    c = casimir(slopes)
    triplet = (casimir(c) - 4*c) / 12
    doublet = (c - 6*triplet) / 4
    centre = slopes - triplet - doublet
    _check(centre, centre[0], "different central calibrations")
    w = centre[0] / (5j/6)
    left, singular, _ = np.linalg.svd((w @ w + w) / 2)
    if np.count_nonzero(singular > 1e-7) != 6:
        raise ValueError("wrong central eigenspace")
    u = left[:, :6]

    def restrict(y):
        return -1j * (u.conj().T @ y @ u)

    p = restrict(triplet) + np.eye(6)/3
    q = restrict(doublet) + np.eye(6)/2
    for family in (p, q):
        _check(family @ family, family, "wrong ray calibration")
    return p, q, restrict(basis)


def _fifth(family, dimension):
    """Turn fixing the first ray and taking the second to the third.

    Products reverse for the abstract adjoint in a nonorthogonal sign basis.
    """
    a, b, c = family
    eye = np.eye(len(a))
    mult = len(a) // dimension
    x = (np.trace(a @ b) / mult).real
    _check(np.trace(a @ c) / mult, x, "unequal face overlaps")
    if not 0 < x < 1:
        raise ValueError("degenerate overlap")
    scale = np.sqrt(x * (1-x))
    f, g = [(eye-a) @ y @ a / scale for y in (b, c)]
    fs, gs = [a @ y @ (eye-a) / scale for y in (b, c)]
    r = np.trace(fs @ g) / mult
    roots = np.exp(2j*np.pi*np.arange(5)/5)
    if dimension == 2:
        if min(abs(roots-r)) > 1e-7:
            raise ValueError("no fifth turn on the doublet")
        turn = a + r * (eye-a)
    else:
        # A point strictly inside an exposed edge fixes both spectral values.
        fractions = (r-roots)/(np.roll(roots, -1)-roots)
        j = np.argmin(np.abs(fractions.imag))
        z, w = roots[j], roots[(j+1) % 5]
        t = (r-z)/(w-z)
        if abs(t.imag) > 1e-7 or not 0 < t.real < 1:
            raise ValueError("no exposed fifth-root edge")
        turn = (a + g @ fs + ((z+w-r)*g-z*w*f) @
                (gs-r.conjugate()*fs) / (1-abs(r)**2))
    _check(np.linalg.matrix_power(turn, 5), eye, "turn failed to close")
    _check(turn @ b, c @ turn, "wrong turn")
    return turn, dict(overlap=float(x), q=[float(r.real), float(r.imag)])


def _rotation(neighbours, a, b, c):
    """Extend a face map across each triangular edge by its other face."""
    def other(i, j, k):
        rest = neighbours[i] & neighbours[j]
        if len(rest) != 2 or k not in rest:
            raise ValueError("expected a labelled triangular face")
        return next(iter(rest - {k}))

    image = {a: a, b: c, c: other(a, c, b)}
    pending = [(a, b, c)]
    for i, j, k in pending:
        for x, y, z in ((i,j,k), (j,k,i), (k,i,j)):
            w = other(x, y, z)
            v = other(image[x], image[y], image[z])
            if w not in image:
                image[w] = v
                pending.append((x, y, w))
            elif image[w] != v:
                raise ValueError("inconsistent incidence")
    if set(image.values()) != set(range(12)):
        raise ValueError("incomplete cell")
    return tuple(image[i] for i in range(12))


def complete(slopes, face, seams):
    """Return 12 slopes in the input sign basis and the two rotation checks."""
    slopes = np.asarray(slopes, float)
    if slopes.shape != (3, 24, 24):
        raise ValueError("expected three real 24 by 24 sign slopes")
    neighbours = [set() for _ in range(12)]
    for a, b in seams:
        neighbours[a].add(b)
        neighbours[b].add(a)
    basis = _basis(slopes)
    p, q, restricted = _split(slopes, basis)
    orbit = {int(i): y for i, y in zip(face, p+q, strict=True)}
    turns, diagnostics = [], []
    for order in ([0,1,2], [1,2,0]):
        perm = _rotation(neighbours, *(face[i] for i in order))
        u, first = _fifth(p[order], 3)
        v, second = _fifth(q[order], 2)
        turns.append((perm, u @ v))
        diagnostics.append(dict(triplet=first, doublet_transpose=second))
    pending = list(orbit)
    for i in pending:
        for perm, turn in turns:
            j = perm[i]
            value = turn @ orbit[i] @ np.linalg.inv(turn)
            if j in orbit:
                _check(orbit[j], value, "inconsistent turn words")
            else:
                orbit[j] = value
                pending.append(j)
    if len(orbit) != 12:
        raise ValueError("orbit does not cover the cell")
    design = restricted.reshape(12, -1).T
    target = np.array([orbit[j] for j in range(12)]).reshape(12, -1).T
    coeff, _, rank, _ = np.linalg.lstsq(design, target, rcond=None)
    _check(design @ coeff.real, target, "outside the generated current")
    if rank != 12 or np.linalg.matrix_rank(coeff.real, tol=1e-7) != 12:
        raise ValueError("dependent port responses")
    answer = np.einsum('ij,ikl->jkl', coeff.real, basis)
    _check(answer[list(face)], slopes, "input not reproduced")
    return answer, diagnostics
