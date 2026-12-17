"""Two Level 2 boundary experiments. Neither reads the target in calibration."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from pathlib import Path

import numpy as np

from .sphere_history import Sphere

HERE = Path(__file__).parent
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]])
LAST = 4


def address(i, j):
    return f"{min(i, j)}-{max(i, j)}"


def ends(label):
    return tuple(int(i) for i in label.split("-"))


def geometry():
    mesh = Sphere(4)
    tri = mesh.blocks[0]
    o = mesh.tip
    a, b, c, d, p, x, y = [
        tri[z] for z in ((0, 1), (1, 0), (2, 0), (0, 2), (1, 1), (1, 2), (2, 1))
    ]
    return mesh, (o, a, b, c, d, p, x, y)


def stencil(receiver):
    mesh, (o, a, b, c, d, p, x, y) = geometry()
    if receiver not in ("A", "B"):
        raise ValueError("Unknown receiver")
    orientation = 1 if receiver == "A" else -1
    if orientation < 0:
        a, b, c, d, x, y = b, a, d, c, y, x
    coeff = defaultdict(F)

    def edge(i, j, val, time=0):
        coeff[address(i, j), time] += orientation * val * (1 if i < j else -1)

    for q in mesh.adj[o]:
        edge(o, q, F(6, 5))
    for path in ((o, a), (o, b), (o, a, d), (o, b, c)):
        for i, j in pairwise(path):
            edge(i, j, -1)
    for u in (-1, 0, 1):
        # 6*u_p + 9*delta^2 u_p minus 2*u_y.
        for i, j in ((o, a), (a, p)):
            edge(i, j, 9 if u else -14, u)
    edge(p, y, -2)
    return dict(coeff)


def scheme(receiver):
    """A neighbouring pair of addresses is read through its third difference."""
    mesh, (_, _, _, _, _, p, x, y) = geometry()
    selected = sorted({s for s, _ in stencil(receiver)})
    singles = set(selected)
    mixed = []
    triangles = {frozenset(t) for t in mesh.triangles}
    for s, t in combinations(selected, 2):
        i, j = ends(s)
        k, l = ends(t)
        union = frozenset((i, j, k, l))
        if union in triangles:
            remaining = sorted({i, j} ^ {k, l})
            m = address(*remaining)
            singles.add(m)
            dot = int(i == k) + int(j == l) - int(i == l) - int(j == k)
            mixed.append((s, t, m, dot))
        else:
            mixed.append((s, t, None, None))
    if (
        address(x, y) in singles
        or address(p, x) in singles
        and address(p, y) in singles
    ):
        raise ArithmeticError("Instrument reaches the held address")
    return sorted(singles), mixed


def operators():
    mesh, _ = geometry()
    incidence = np.eye(len(mesh.ids))
    matrix = np.array([incidence[j] - incidence[i] for i, j in sorted(mesh.edges)])
    matrix /= np.sqrt([len(n) / 6 for n in mesh.adj])
    w, u = np.linalg.eigh(matrix.T @ matrix)
    b = matrix @ u[:, 1:]
    return w[1:], {
        address(i, j): v for (i, j), v in zip(sorted(mesh.edges), b, strict=True)
    }


def signs(w, labels):
    """Prepare one or two code bits and evaluate the Pauli settings on fresh copies."""
    words = np.array(list(product((0, 1), repeat=len(labels))))
    axes = (
        [X, Y]
        if len(labels) == 1
        else [np.kron(i, j) for i, j in product((X, Y), repeat=2)]
    )
    modes = words @ np.stack(labels)
    delta = modes[:, None, :] - modes[None, :, :]
    static = words.sum(axis=1) - (modes**2 / w).sum(axis=1)
    omega = np.sqrt(w * (1 - w / 36))
    phi = 2 * np.arcsin(np.sqrt(w) / 6)
    result = []
    for n in range(LAST + 1):
        phase = n * static / 12 + (modes**2) @ (np.sin(n * phi) / (4 * w * omega))
        gamma = delta**2 @ ((1 - np.cos(n * phi)) / (4 * w * omega))
        density = np.exp(-gamma + 1j * (phase[:, None] - phase[None, :])) / len(words)
        if np.linalg.eigvalsh(density)[0] < -1e-10:
            raise ArithmeticError("Invalid joint probabilities")
        result.append([float(np.trace(density @ x).real) for x in axes])
    return result


def prepare():
    w, rows = operators()
    data = {}
    for receiver in ("A", "B"):
        one, two = scheme(receiver)
        data[receiver] = {
            "single": {i: signs(w, [rows[i]]) for i in one},
            "joint": {
                s + "/" + t: signs(w, [rows[s], rows[t]])
                for s, t, z, _ in two
                if z is None
            },
        }
    return data


def covariance(record, receiver):
    def single(s):
        a, b = np.asarray(record["single"][s]).T
        return a - 1j * b

    def ordered(v, scale):
        if np.min(abs(v)) < 1e-8:
            raise ValueError("Lost coherence")
        before = np.r_[v[1].conjugate(), v[:-2]]
        return -scale * np.log(v[1:] * before / v[:-1] ** 2)

    one, two = scheme(receiver)
    table = {(s, s): ordered(single(s), 324) for s in one}
    for s, t, m, dot in two:
        if m is not None:
            v = dot * (table[s, s] + table[t, t] - table[m, m]) / 2
        else:
            xx, xy, yx, yy = np.asarray(record["joint"][s + "/" + t]).T
            z = (xx - yy - 1j * (xy + yx)) / (single(s) * single(t))
            v = ordered(z, 162)
        table[s, t] = table[t, s] = v
    return table


def infer(record, receiver, erase=False):
    table = covariance(record, receiver)
    weights = stencil(receiver)
    values = []
    for n in (0, 1):
        z = 0j
        for (s, j), a in weights.items():
            for (t, k), b in weights.items():
                if erase and s != t:
                    continue
                lag = n + j - k
                c = table[s, t][abs(lag)]
                z += float(a * b) * (c if lag >= 0 else c.conjugate())
        values.append(z)
    return values


def direct():
    w, rows = operators()
    *_, x, y = geometry()[1]
    v = rows[address(x, y)]
    return [
        (v**2 * 9 / np.sqrt(w * (1 - w / 36)))
        @ np.exp(-2j * n * np.arcsin(np.sqrt(w) / 6))
        for n in range(2)
    ]


def hit(c):
    z = np.exp(-(c[0].real + c[1]) / 324 - 1j / 6)
    return [float((1 + z.real) / 2), float((1 - z.imag) / 2)]


def report(data):
    held = direct()
    out = {
        "domain": "Fully enrolled Level 2. Computed sign means on fresh copies at stops 0 through 4. Bound assumes absolute error 1e-10 per complex log coherence. No empirical noise model.",
        "vertices_o_a_b_c_d_p_x_y": list(geometry()[1]),
        "direct": hit(held),
    }
    for label, record in data.items():
        coeff = stencil(label)
        u = sum(abs(v) for v in coeff.values())
        c = infer(record, label)
        out[label] = {
            "single": len(record["single"]),
            "joint": len(record["joint"]),
            "coefficient_l1": str(u),
            "prediction": hit(c),
            "error_bound": float(F(1944, 324) * u**2 / F(10**10)),
            "erase_mixed": hit(infer(record, label, True)),
        }
    return out


if __name__ == "__main__":
    data = json.loads((HERE / "boundary_signs.json").read_bytes())
    print(json.dumps(report(data), indent=2))
