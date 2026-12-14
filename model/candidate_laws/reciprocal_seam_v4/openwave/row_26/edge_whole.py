"""The bias forced by a decreasing whole-path weight on the conserved Q."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import edge_calibration as edge
from . import full_branches as lines

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10


def certificate(data):
    """Use integer enclosures for the 19 nontrivial initial spectral sums."""
    u = data["scale"]
    assert data["error_units"] == 1 and sum(data["ranks"]) == 243
    xy = data["xy"]
    q = [9 * x + 4 * y for x, y in xy]  # Not the middle score called Q in the input.
    order = sorted(range(len(q)), key=q.__getitem__)
    assert len(order) == 21 and order[0] == 9 and data["ranks"][9] == 21
    gaps = [q[j] - q[i] - 26 for i, j in zip(order, order[1:], strict=False)]
    assert min(gaps) * 1000 > 45 * u
    odd, branch, error = 0, 0, 0
    bounds = []
    # Ground space has exact zero bias and mixed population. Both complete
    # traces vanish exactly too, by equal ranks. Only interior sums matter.
    for j in order[1:-1]:
        n = data["ranks"][j]
        x, y = xy[j]
        _, low, high, _ = data["B"][j]
        odd += n * (y - x)
        branch += n * (low - high)
        error += 2 * n
        bounds.append([odd - error, branch - error, 6 * odd - branch - 7 * error])
    assert min(b[0] for b in bounds) * 8 > 5 * u and min(map(min, bounds)) > 0
    return dict(
        scale=u,
        order=order,
        min_gap_lower=min(gaps),
        columns=["inner_minus_outer", "low_minus_high", "six_bias_minus_split"],
        prefix_lower=bounds,
    )


def charge():
    eye = np.eye(243)
    p = [(eye - edge.src.o.swaps(3)(i, i + 1)) / 2 for i in range(4)]
    t = [eye - (1 + 1j) * x for x in p]
    q = sum(
        p[a] + 2 * t[a].conj().T @ p[b] @ t[a] for a, b in ((0, 1), (2, 1), (2, 3))
    ) + 2 * (p[0] + p[3])
    return q, (t[0] @ t[2], t[1] @ t[3])


def preparations(g):
    q, layers = charge()
    levels, v = np.linalg.eigh(q)
    assert sum(levels < 1e-8) == 21 and levels[21] > 0.81
    symmetric = v[:, :21] @ v[:, :21].conj().T / 21
    w = np.exp(-g * levels)
    whole = (v * (w / w.sum())) @ v.conj().T
    local = edge.reference(g, layers)[0]
    p = np.vdot(edge.src.o.region(local, 0, 2), edge.src.o.patch.a.ODD).real
    assert 0 < 3 * p < 1
    matched = 3 * p * np.eye(243) / 243 + (1 - 3 * p) * symmetric
    return q, layers, dict(local=local, whole=whole, matched=matched)


def pack(x):
    return np.rint(UNIT * np.asarray(x)).astype(int).tolist()


def read():
    proof = certificate(lines.read())
    g = 2 * edge.src.o.patch.prepare()[0] / 7
    q, layers, trials = preparations(g)
    ref = trials["local"]
    p, basis = np.linalg.eigh(ref)
    repeat = edge.src.repeat_effect(False)
    rows = {}
    for name, rho in trials.items():
        rates = [np.vdot(repeat, edge.src.o.region(rho, j, 2)).real for j in (0, 2)]
        hist = edge.tables(rho, layers, 1)[0]
        delta = (basis.conj().T @ (rho - ref) @ basis).diagonal().real
        rows[name] = dict(
            outer_inner_repeat=pack(rates),
            triple=pack(hist),
            score=pack(np.vdot(q, rho).real),
            triple_slopes=pack(
                (hist - edge.target(g)) @ -np.log(edge.target(g) / edge.RANK)
            ),
            whole_slope=pack(-delta @ np.log(p)),
        )
    return dict(
        chart=json.loads(edge.OUT.read_bytes())["chart"],
        full_branches_sha256=sha256(lines.OUT.read_bytes()).hexdigest(),
        certificate=proof,
        unit=UNIT,
        gain=pack(g),
        trials=rows,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
