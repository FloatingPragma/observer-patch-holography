"""Paid four-visit peaks when singlet separation is checked at both endpoints."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import eye

from . import paid_breakup as p

OUT = Path(__file__).with_suffix(".json")
WEIGHTS = (3, 5, 2, 0)
LOWER = {"N": 2.12, "P": 1.5}
PENALTY = 5
UNIT = p.UNIT


def bound(g, v, start, side):
    y = v
    price = 0
    for j, layer in enumerate(p.layers(start)):
        price += WEIGHTS[(start + j) % 4] * (y.conj().T @ (g.generator(layer) @ y))
        y = g.layer(layer) @ y
    # Only the end of the sweep is compared with the release detector.
    end = v.T @ y
    target = (
        price / sum(WEIGHTS) + PENALTY * (eye(v.shape[1]) - end.conj().T @ end)
    ).toarray()
    assert np.max(abs(target - target.conj().T)) < 1e-10
    target[np.diag_indices_from(target)] -= LOWER[side] + 0.0002
    factor = np.linalg.cholesky(target)
    assert np.linalg.norm(factor @ factor.conj().T - target, np.inf) < 1e-9


def launch(g, start, side):
    # Nonempty matching histories. Initial supports are supplied.
    left = start in (1, 2)
    weak = 5 if side == "N" else 4
    word = [5, 4, 0, weak] + [1] * 6 if left else [1] * 6 + [5, 0, 4, weak]
    z = np.zeros((len(g.data[0]), 5), complex)
    z[np.all(g.data[0] == word, axis=1)] = g.det
    x = z.ravel()
    if not left:
        x = g.gate(7).conj().T @ x
    rows = p.layers(start)
    pivot = rows.index(p.f.LAYERS[0 if left else 1])
    for layer in reversed(rows[:pivot]):
        x = g.layer(layer).conj().T @ x
    return x


def early(g):
    # Just after B, place the vacancy at 7 with the last two holders weak.
    w = g.data[0]
    ids = (w[:, 7] == 0) & (w[:, 8:] != 1).all(1)
    post = eye(len(g.y), format="csr")[:, np.repeat(ids, 5)]
    first = g.layer(p.layers(1)[0]).conj().T @ post
    assert first.shape == (12600, 105)
    matrix = sum(
        w * h for w, h in zip((449, 104, 0, 447), p.forms(g, first, 1), strict=True)
    )
    _, trial = eigh(matrix.toarray(), subset_by_index=[0, 0])
    return first @ trial[:, 0]


def observe(g, v, start, x):
    assert abs(np.linalg.norm(x) - 1) < 1e-11
    stops = []
    prices = []
    hits = []
    receiver = []
    # The end-of-four test stops before the next change of partners.
    for j, layer in enumerate(p.layers(start)):
        hits.append(np.linalg.norm(v.T @ x) ** 2)
        field = g.y @ abs(x) ** 2
        odd = [np.linalg.norm(x - g.gates[k][0] @ x) ** 2 / 4 for k in layer]
        stops.append(p.digits([field, *odd]))
        prices.append(field + np.pi / 2 * sum(odd))
        if j:
            old = p.layers(start)[j - 1]
            record = {}
            for k in old + layer:
                loss = np.asarray(
                    p.meter.read_bank(g, k, k in layer, x[:, None], None)
                )[:, 0, 0]
                record[str(k)] = p.digits(loss / p.meter.SCALE)
            receiver.append(record)
        x = g.layer(layer) @ x
    hits.append(np.linalg.norm(v.T @ x) ** 2)
    return dict(
        gap=p.digits(hits), prices=p.digits(prices), visits=stops, receiver=receiver
    )


def run():
    raw = p.OUT.read_bytes()
    old = json.loads(raw)
    chart = p.f.cuts.s.wiring(False)
    assert all(old[k] == v for k, v in chart.items())
    out = dict(
        **chart,
        unit=UNIT,
        peak_sha256=sha256(raw).hexdigest(),
        weights=list(WEIGHTS),
        penalty=PENALTY,
    )
    for side in "NP":
        g, all_columns = p.f.panel(side)
        v = all_columns[:, :1440]
        assert np.max(g.y) <= 199 / 108
        checks = []
        for start in range(4):
            bound(g, v, start, side)
            checks.append(observe(g, v, start, launch(g, start, side)))
        out[side] = dict(floor=round(LOWER[side] * UNIT), controls=checks)
        if side == "P":
            out["early"] = observe(g, v, 1, early(g))
    return out


if __name__ == "__main__":
    OUT.write_text(json.dumps(run(), indent=2) + "\n")
