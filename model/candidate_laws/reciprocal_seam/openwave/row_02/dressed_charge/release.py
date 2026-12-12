"""Release a charged tag with a quantized field on a finite contact graph."""

from math import exp, sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, cg, eigsh


def displacement(z, order):
    """Vacuum or vacuum-plus-one compression of exp(z.(a† - a))."""
    scale = exp(-(z @ z) / 2)
    if order == 0:
        return np.array([[scale]])
    if order != 1:
        raise ValueError("Only vacuum and one-photon trial spaces are implemented.")
    d = len(z)
    out = np.empty((1 + d, 1 + d))
    out[0, 0] = 1
    out[1:, 0] = z
    out[0, 1:] = -z
    out[1:, 1:] = np.eye(d) - np.outer(z, z)
    return scale * out


def compression(potential, frequencies, links, gain=1., order=1):
    """Compute PHP and PH(1-P)HP. A link (i,j,z) sends i to j by D(z)."""
    if gain < 0 or np.min(frequencies) <= 0:
        raise ValueError("The swap and free field must have nonnegative energies.")
    count = len(potential)
    incoming = [[] for _ in range(count)]
    for i, j, z in links:
        if i == j or len(z) != len(frequencies):
            raise ValueError("Expected distinct endpoints and one kick per mode.")
        incoming[j].append((i, z))
        incoming[i].append((j, -z))
    free = np.r_[0., frequencies] if order else np.zeros(1)
    field_size = len(free)
    n = count * field_size
    a = sparse.diags(np.concatenate([
        free + v + gain * len(incident) / 2
        for v, incident in zip(potential, incoming)
    ]), format="csr")
    # The field and longitudinal energy preserve P. Only the swaps can leak.
    # Compose real Weyl shifts *before* projecting, including closed returns.
    first, second = [], []
    for k, incident in enumerate(incoming):
        for i, z in incident:
            first.append((k, i, -gain/2 * displacement(z, order)))
            for j, w in incident:
                second.append((i, j, gain**2/4 * displacement(w - z, order)))

    def blocks(entries):
        # Sum coincident paths even when two positions have multiple contacts.
        matrix = sparse.csr_matrix((n, n))
        if entries:
            r, c, data = zip(*entries)
            offsets = np.arange(field_size)
            x = np.asarray(r)[:, None, None] * field_size + offsets[None, :, None]
            y = np.asarray(c)[:, None, None] * field_size + offsets[None, None, :]
            x, y = np.broadcast_arrays(x, y)
            matrix = sparse.csr_matrix((np.ravel(data), (x.ravel(), y.ravel())), shape=(n, n))
        return matrix

    hopping = blocks(first)
    loss = blocks(second) - hopping @ hopping
    return a + hopping, (loss + loss.T)/2


def lowest(matrix, count=2):
    if matrix.shape[0] <= max(32, count + 1):
        values, vectors = np.linalg.eigh(matrix @ np.eye(matrix.shape[0]))
        return values[:count], vectors[:, :count]
    seed = np.random.default_rng(1013).normal(size=matrix.shape[0])
    return eigsh(matrix, k=count, which="SA", v0=seed, tol=1e-12)


def angle_bound(a, b, values, f, floor, lower, eta):
    """Control the eigenvector via a weighted bound on the coupling to Q."""
    u = values[0]
    coarse = sqrt(max(0., (u-lower[0])/(lower[1]-lower[0])))
    if eta is None:
        return coarse, coarse
    if eta <= 0 or eta >= floor - u:
        raise ValueError("Invalid trial constant for the field complement.")
    # On f-perp we need B <= eta (A-u). Adding a projector onto f can
    # establish the inequality there while leaving that compression intact.
    shifted = a - b/eta
    test = LinearOperator(
        a.shape, matvec=lambda v: shifted @ v + (f * (f @ v.ravel())).reshape(v.shape)
    )
    margin = lowest(test, 1)[0][0] - u
    if margin <= 1e-8:
        raise ValueError("The chosen complement estimate did not pass.")
    tail = sqrt(max(0., float(f @ (b @ f)))) / (floor-u-eta)
    return min(coarse, tail * sqrt(1 + eta/(values[1]-u))), min(coarse, tail)


def input_weight(a, b, u, f, lower, sine, tail, index):
    """Bound the ground weight of a specified position and the c5 vacuum."""
    w = np.zeros_like(f)
    w[index] = 1
    rhs = w - f * (f @ w)
    reduced = LinearOperator(
        a.shape, matvec=lambda v: a @ v - u*v + (f * (f @ v.ravel())).reshape(v.shape)
    )
    # An approximate inverse is sufficient. Include the defect explicitly.
    r = cg(reduced, rhs, atol=1e-14, rtol=1e-10)[0]
    r -= f * (f @ r)
    norm = np.linalg.norm
    error = tail * sqrt(max(0., float(r @ (b @ r))))
    error += sine * (norm(rhs - (a @ r - u*r)) + (u-lower) * norm(r))
    overlap = abs(f[index])
    return [max(0., sqrt(1-sine**2) * overlap - error)**2, min(1., (overlap+error)**2)]


def enclose(potential, frequencies, links, gain=1., order=1, eta=None, home=None):
    """Enclose the bottom two levels and ground-state detector probabilities."""
    a, b = compression(potential, frequencies, links, gain, order)
    upper, vectors = lowest(a)
    floor = float(min(potential) + (order+1) * min(frequencies))
    if len(upper) < 2 or upper[1] >= floor:
        raise ValueError("No second Ritz line below the complementary field bound.")
    lower, _ = lowest(a - b/(floor-upper[1]))
    f = vectors[:, 0]
    # Tighten the ground bound by using its own energy ceiling.
    lower[0] = lowest(a - b/(floor-upper[0]), 1)[0][0]
    gap = lower[1] - upper[0]
    if gap <= 0:
        raise ValueError("The ground line is not isolated by the stated bounds.")
    sine, tail = angle_bound(a, b, upper, f, floor, lower, eta)
    columns = f.reshape(len(potential), -1)
    result = dict(
        ground=[float(lower[0]), float(upper[0])],
        first=[float(lower[1]), float(upper[1])],
        tail_floor=floor,
        photon_residual=sqrt(max(0., float(f @ (b @ f)))),
        detector_error=sine,
    )
    if home is not None:
        result["input_weight"] = input_weight(
            a, b, upper[0], f, lower[0], sine, tail, home * columns.shape[1]
        )
    return result, columns
