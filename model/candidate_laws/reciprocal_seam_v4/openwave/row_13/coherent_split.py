"""Free separation at a strictly lower D price with no initial layout reading."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from . import separation_work as previous
from . import whole_sweep as u

OUT = Path(__file__).with_suffix(".json")
Q = u.Q
LIMIT = {"N": 38, "P": 35}
# Candidate lower bounds for the rounded amplitude map in millionths.
CHECK = {"ULL": 1910, "ULU": 3420, "UUL": 1620}


def tag(w):
    ranks = w.replace("0", "")
    triples = [ranks[i : i + 3] for i in range(0, 9, 3)]
    if not all(t.count("1") == 2 for t in triples):
        return ""
    return "".join("U" if "4" in t else "L" for t in triples)


def squares(w, side):
    q = -3 if side == "P" else 0
    total = 0
    for c in w:
        q += {"0": 0, "1": 1, "4": 0, "5": -3}[c]
        total += q * q
    assert q == 0
    return total


def accepted(w, side, order):
    central = w[5] == w[6] and (w[5] != "1" or w[:5].count("1") % 2 == 0)
    return (
        w.startswith("40")
        and central
        and tag(w) == order
        and squares(w, side) < LIMIT[side]
    )


def close(words, links):
    out = set(words)
    for j in links:
        out |= {w[:j] + w[j : j + 2][::-1] + w[j + 2 :] for w in out}
    return out


def reach(words, layers):
    stages = [set(words)]
    for links in layers:
        stages.append(close(stages[-1], links))
    return stages


def propagate(starts, side, order, layers):
    """Keep all colour directions on every layout able to reach a hit."""
    fwd = reach(starts, layers)
    targets = sorted(w for w in fwd[-1] if accepted(w, side, order))
    rev = reach(targets, layers[::-1])[::-1]
    n = len(starts)
    v = np.eye(5 * n, dtype=np.int64)[:, ::5] * Q
    v = csr_matrix(v), csr_matrix(np.zeros_like(v))
    pos = list(starts)
    for j, links in enumerate(layers):
        basis = sorted(close(fwd[j] & rev[j], links))
        assert len(basis) <= 1620
        old = {w: i for i, w in enumerate(pos)}
        ids = np.array([old.get(w, len(pos)) for w in basis])
        ids = (5 * ids[:, None] + np.arange(5)).ravel()
        rows = np.flatnonzero(ids < 5 * len(pos))
        lift = csr_matrix(
            (np.ones(len(rows), np.int64), (rows, ids[rows])),
            shape=(len(ids), 5 * len(pos)),
        )
        v = tuple(lift @ z for z in v)
        w = np.array([list(map(int, word)) for word in basis])
        stride = 6 ** np.arange(11, -1, -1)
        cuts = np.cumsum(np.array([0, 1, 1, 1, 0, -3])[w], 1) - 3 * (side == "P")
        assert not cuts[:, -1].any()
        for step in u.layer((w, stride, w @ stride, cuts), links):
            v = u.mul(step, v)
        pos = basis
    ids = [5 * pos.index(word) for word in targets]
    return targets, tuple(z[ids, :].toarray() for z in v)


def positive(matrix, micros):
    """Sylvester test on the exact real form of M* M minus the proposed floor."""
    x, y = (a.astype(object) for a in matrix)
    real = x.T @ x + y.T @ y
    imag = x.T @ y - y.T @ x
    m = np.block([[real, -imag], [imag, real]]) * 10**12
    m -= (micros * Q) ** 2 * np.eye(len(m), dtype=object)
    return sylvester(m)


def sylvester(m):
    assert np.array_equal(m, m.T)
    # Fraction-free elimination. Each positive pivot is a leading minor.
    prev = 1
    while len(m):
        d = m[0, 0]
        if d <= 0:
            return False
        m = d * m[1:, 1:] - np.outer(m[1:, 0], m[0, 1:])
        assert not (m % prev).any()
        m = m // prev
        prev = d
    return True


def bases(n):
    eye = np.eye(n)
    probes = list(eye)
    for i in range(n):
        for j in range(i + 1, n):
            probes += [(eye[i] + phase * eye[j]) / np.sqrt(2) for phase in (1, 1j)]
    return np.column_stack(probes)


def all_outputs(side, starts, targets, layers):
    """Independent floating propagation. D leaves the final mean and hits alone."""
    t = previous.t
    g, _ = t.f.panel(side)
    _, ray = previous.selected(g, side)
    data, _ = t.extension(g, side)
    w, stride, codes, cuts = data

    def indices(words):
        nums = np.array([list(map(int, w)) for w in words]) @ stride
        idx = codes.searchsorted(nums)
        assert np.array_equal(codes[idx], nums)
        return idx

    tr = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in g.signs]
    gates = [t.m.gate(k, data, tr) for k in range(11)]
    v = np.zeros((len(w), 5, len(starts)), complex)
    v[indices(starts), :, np.arange(len(starts))] = ray
    price = (cuts**2).sum(axis=1)
    assert price.max() < 432
    phase = np.exp(-1j * price / 108)[:, None, None]
    assert layers[-1] == [5]
    for links in layers[:-1]:
        v *= phase
        for k in links:
            gates[k](v)
    hit = ray @ v[indices(targets)]
    # Compare the sign of D on every output, keeping its electric write.
    ix = codes.searchsorted(codes + (w[:, 6] - w[:, 5]) * (stride[5] - stride[6]))
    z = v[ix]
    pair = (w[:, 5] == 1) & (w[:, 6] == 1)
    rank = (w[:, :5] == 1).sum(1)
    for k, sign in enumerate(g.signs):
        keep = pair & (rank == k)
        z[keep] = sign @ v[keep]
    x = v.reshape(-1, len(starts))
    assert np.max(abs(x.conj().T @ x - np.eye(len(starts)))) < 1e-11

    def means(y):
        probes = bases(len(starts))
        matrix = x.conj().T @ y.reshape(x.shape)
        return previous.pack(np.diag(probes.conj().T @ matrix @ probes).real)

    return hit, dict(
        electric=means(price[:, None, None] * v / 432), odd=means((v - z) / 2)
    )


def mean_floor(trial):
    # Infer the change of the full D generator.
    # All input prices are known on this span. Use a rational approximation
    # of pi/2 with error below 1e-9 and entries scaled by 10^21.
    estimates = [
        4 * 10**9 * x + 1570796327 * y
        for x, y in zip(trial["electric"], trial["odd"], strict=True)
    ]
    n = len(trial["starts"])
    x = 2 * np.diag(np.array(estimates[:n], dtype=object))
    y = x * 0
    it = iter(estimates[n:])
    for i in range(n):
        for j in range(i + 1, n):
            base = estimates[i] + estimates[j]
            x[i, j] = x[j, i] = 2 * next(it) - base
            y[i, j] = base - 2 * next(it)
            y[j, i] = -y[i, j]
    unit = 2 * 10**21
    x *= 108
    y *= 108
    x -= unit * np.diag(np.array(trial["opening_squares"], dtype=object))
    block = np.block([[x, -y], [y, x]])
    return sylvester(block - 108 * unit * 495 // 1000 * np.eye(2 * n, dtype=object))


def read():
    raw = previous.OUT.read_bytes()
    record = json.loads(raw)
    layers = record["layers"] * 3
    out = {}
    for order, micros in CHECK.items():
        side = "N" if order == "ULL" else "P"
        starts = [w for w in record[side]["starts"] if tag(w) == order]
        prices = [squares(w, side) for w in starts]
        assert len(starts) == 8 and min(prices) == LIMIT[side]
        targets, (x, y) = propagate(starts, side, order, layers)
        assert positive((x, y), micros)
        # Extra control. Choose two coherent launches with an observable cross term.
        m = (x + 1j * y) / Q
        hit, rates = all_outputs(side, starts, targets, layers)
        assert (
            np.max(abs(np.linalg.norm(hit, axis=0) - np.linalg.norm(m, axis=0))) < 6e-6
        )
        gram = (m.conj().T @ m).real
        assert np.max(abs(hit.conj().T @ hit - m.conj().T @ m)) < 1e-7
        i, j = np.unravel_index(np.abs(np.triu(gram, 1)).argmax(), gram.shape)
        centre = (gram[i, i] + gram[j, j]) / 2
        out[order] = dict(
            **rates,
            starts=starts,
            opening_squares=prices,
            targets=targets,
            closing_squares=[squares(w, side) for w in targets],
            amplitude_floor_millionths=micros - 17,
            pair=[int(i), int(j)],
            plus_marked_minus_trillionths=[
                round(10**12 * (centre + s * gram[i, j])) for s in (1, 0, -1)
            ],
        )
    assert all(mean_floor(trial) for trial in out.values())
    return dict(separation_sha256=sha256(raw).hexdigest(), trials=out)


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
