"""Four active prices after a released gap, including payments at each switch."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh

from . import finite_threshold as f, switch_receiver as meter

OUT = Path(__file__).with_suffix(".json")
REF = OUT.with_name("split_mark.json")
UNIT = 10**9
WEIGHTS = {"N": (0, 223, 383, 394), "P": (0, 214, 385, 401)}
FLOOR = {"N": 1438, "P": 1483}


def layers(start):
    return f.LAYERS[start:] + f.LAYERS[:start]


def forms(g, v, start):
    costs = []
    for layer in layers(start):
        costs.append(v.conj().T @ (g.generator(layer) @ v))
        v = g.layer(layer) @ v
    return costs


def check_lower(form, floor):
    """A triangular factor with an explicit absolute row-sum check."""
    a = form.toarray() - np.eye(360) * floor
    factor = np.linalg.cholesky(a)
    assert np.linalg.norm(a - factor @ factor.conj().T, np.inf) < 1e-10


def digits(a):
    return np.rint(UNIT * np.asarray(a)).astype(np.int64).tolist()


def witness(g, v, start, costs, weights, floor=None):
    # A proposed separated preparation. Its optimality is not assumed.
    form = sum(q * b for q, b in zip(weights, costs, strict=True)) / sum(weights)
    if floor is not None:
        check_lower(form, floor / 1000 + 0.00015)
        _, columns = eigh(form.toarray(), subset_by_index=(0, 0))
    else:
        _, columns = eigsh(form, k=1, which="SA", v0=np.ones(v.shape[1]), tol=1e-11)
    y = columns[:, 0]
    x = v @ y
    assert abs(np.linalg.norm(x) - 1) < 1e-12
    rates, values, changes = [], [], []
    controls = []
    hits = [np.linalg.norm(v.T @ x) ** 2]
    for j, layer in enumerate(layers(start)):
        field = g.y @ abs(x) ** 2
        odds = [np.linalg.norm(x - g.gates[k][0] @ x) ** 2 / 4 for k in layer]
        value = field + np.pi / 2 * sum(odds)
        assert abs(value - np.vdot(y, costs[j] @ y)) < 1e-10
        rates.append(digits([field, *odds]))
        values.append(value)
        if j:
            last = layers(start)[j - 1]
            # Independent terminal replica contact readings, two phases.
            trials = {
                str(k): np.array(meter.read_bank(g, k, k in layer, x[:, None], None))[
                    :, 0, 0
                ]
                for k in last + layer
            }
            controls.append({k: digits(a / meter.SCALE) for k, a in trials.items()})
            old = sum(np.linalg.norm(x - g.gates[k][0] @ x) ** 2 / 4 for k in last)
            changes.append(np.pi / 2 * (sum(odds) - old))
            assert abs(changes[-1] - value + values[j - 1]) < 1e-10
        x = g.layer(layer) @ x
        hits.append(np.linalg.norm(v.T @ x) ** 2)
    return dict(
        weights=list(weights),
        visits=rates,
        retained=digits(hits),
        prices=digits(values),
        receiver=controls,
        switches=digits(changes),
    )


def run():
    ref = json.loads(REF.read_bytes())
    route = f.cuts.s.wiring(False)
    assert all(ref[k] == v for k, v in route.items())
    answer = dict(**route, unit=UNIT, blank_sha256=sha256(REF.read_bytes()).hexdigest())
    for side in "NP":
        g, all_columns = f.panel(side)
        v = all_columns[:, :360]
        # Omit D from the average, but keep the D turn and all electric writes.
        for j in range(4):
            costs = forms(g, v, j)
            abc = sum(row for k, row in enumerate(costs) if (j + k) % 4 != 3) / 3
            check_lower(abc, 1.3982)
        row = dict(triples=witness(g, v, 3, costs, WEIGHTS[side], FLOOR[side]))
        if side == "P":
            tail = all_columns[:, 360:1440]
            row["weak_control"] = witness(
                g, tail, 1, forms(g, tail, 1), (317, 222, 98, 364)
            )
        answer[side] = row
    return answer


if __name__ == "__main__":
    OUT.write_text(json.dumps(run(), indent=2) + "\n")
