"""Independent full 240-port propagation using the computational memory and native 99-word contact."""

from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.executable_model import federation

HERE = Path(__file__).resolve().parent


def operator(car, x, w, s, t, k, marked, *, quiet_private=False):
    """Sum native contacts over every port configuration, including each private degree term."""
    n = car.n
    if t:
        first, second = (
            np.triu_indices(n, 1) if s == t else np.where(~np.eye(n, dtype=bool))
        )
    else:
        first, second = np.arange(n), None
    m = len(first)
    lookup = np.full((n, n), -1, dtype=np.int32)
    loads = np.ones((n, m), dtype=np.int8)
    label = np.arange(m, dtype=np.int32)
    loads[first, label] += s
    if t:
        lookup[first, second] = label
        if s == t:
            lookup[second, first] = label
        loads[second, label] += t
    a, b = law.local_term_parts()
    full = a + k * b
    blank = full[:9, :9]
    diagonal = np.zeros(m)
    cols, rows, coeffs = [], [], []
    for i, j in car.seams:
        if marked and {i, j} == {x, w}:
            continue
        word = 3 * loads[i] + loads[j]
        diagonal += blank[word, word]
        ii = np.flatnonzero(loads[i] != loads[j])
        u, v = loads[i, ii], loads[j, ii]
        coeffs.append(blank[3 * v + u, 3 * u + v])

        def swap(pos):
            a = pos[ii]
            return np.where(a == i, j, np.where(a == j, i, a))

        rows.append(lookup[swap(first), swap(second)] if t else swap(first))
        cols.append(ii)
    if not quiet_private:
        for i in np.flatnonzero(car.degree < 6):
            diagonal += k * (int(6 - car.degree[i])) * (loads[i] ** 2 - 1)
    diagonal -= 6 * k * (1 + int(bool(t)))
    base = sparse.coo_matrix(
        (np.concatenate(coeffs), (np.concatenate(rows), np.concatenate(cols))),
        shape=(m, m),
    ).tocsr() + sparse.diags(diagonal)
    assert (base - base.T).nnz == 0
    if not marked:
        return base, loads, lookup, np.ones(1)
    labels = [1 + law.LABELS.index((coin, d)) for coin, d in product((0, 1), (-2, 2))]
    word = 3 * loads[x] + loads[w]
    blocks = [[None for _ in labels] for _ in labels]
    for wi in range(9):
        ix = np.array([9 * head_label + wi for head_label in labels])
        other = np.ones(99, dtype=bool)
        other[ix] = False
        assert np.max(abs(full[np.ix_(other, ix)])) < 1e-12
    for i, li in enumerate(labels):
        for j, lj in enumerate(labels):
            v = full[9 * li + word, 9 * lj + word]
            blocks[i][j] = (
                sparse.diags(v, format="csr") if np.any(abs(v) > 1e-13) else None
            )
            if i == j:
                blocks[i][i] = base if blocks[i][i] is None else base + blocks[i][i]
    head = law.echo()[:, law.SRC.index((2, 0))].reshape(11, 9)[
        labels, law.SRC.index((1, 1))
    ]
    return sparse.bmat(blocks, format="csr"), loads, lookup, head


def predicted(car, x, w, y, s, t, k, marked):
    h, loads, lut, head = operator(car, x, w, s, t, k, marked)
    m = loads.shape[1]

    def idx(i):
        return lut[i, w] if t else i

    init = np.zeros((m, 2), complex)
    init[idx(x)] = [1, 1]
    init[idx(y)] = [1, -1]
    init = np.kron(head[:, None], init / np.sqrt(2))
    phase = expm_multiply(-1j * h / 32, init).reshape(len(head), m, 2)
    if t:
        spectators = [i for i in range(car.n) if i not in (x, y)]
        left, right = lut[x, spectators], lut[y, spectators]
    else:
        left, right = [x], [y]
    a, b = phase[:, left], phase[:, right]
    currents = -2 * (a.conj() * b).sum(axis=(0, 1)).imag
    wave = (phase[:, :, 0] - phase[:, :, 1]).reshape(-1) / np.sqrt(2)
    end = expm_multiply(-3j * h / 32, wave).reshape(len(head), m)
    assert abs((abs(end) ** 2).sum() - 1) < 2e-12
    hit = (abs(end[:, loads[x] == 1 + s]) ** 2).sum()
    return currents, hit, h.shape[0]


def source_alone(car, x, w, s, t, k, marked):
    if t != s:
        return 0.0
    h, _, _, head = operator(car, x, w, s, 0, k, marked)
    init = np.zeros(car.n)
    init[w] = 1
    a = expm_multiply(-1j * h / 8, np.kron(head, init)).reshape(len(head), car.n)
    return (abs(a[:, x]) ** 2).sum()


def run():
    phase = json.loads((HERE / "records.json").read_bytes())["boards"]["20_8"]
    position = json.loads((HERE / "position_records.json").read_bytes())["boards"][
        "20_8"
    ]
    car = federation(0)
    x, w = phase["x"], phase["stock"]
    max_dim = 0
    errors = []
    for arm, y in phase["receivers"].items():
        for s, t, L in product((-1, 1), (-1, 0, 1), (0, 1)):
            currents, p, dimension = predicted(car, x, w, y, s, t, 8, L)
            max_dim = max(max_dim, dimension)
            word = 2 * L + int(t != 0)
            for i, v in enumerate(currents):
                hist = phase["current"][arm][str(s)]["linked/sparse"][-1][i][word][
                    1 + t
                ]
                n = sum(hist)
                res = abs((hist[0] - hist[1]) / n - v)
                errors.append(res)
                assert res < 2 * math.sqrt(math.log(2 * 256 / 0.01) / (2 * n)) + 2e-9
            for mode, pred in (
                ("released", p),
                ("source_only", source_alone(car, x, w, s, t, 8, L)),
            ):
                frame = position[arm][str(s)][mode]["linked/sparse"][-1]
                n = frame["source"][word][t + 1]
                c = frame["arrived"][word][t + 1]
                res = abs(c / n - pred)
                errors.append(res)
                assert res < math.sqrt(math.log(2 * 256 / 0.01) / (2 * n)) + 2e-9
    return dict(
        verified=len(errors),
        largest_operator_dimension=max_dim,
        maximum_absolute_difference=float(max(errors)),
        complete_board_ports=car.n,
        truncated_paths=False,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
