"""Distinguish terminal recovery, free close reports and monitored survival on Level 202."""

import numpy as np
from scipy.linalg import eigh

from .. import records
from . import branches, ceiling, guides, trees

# Dual weights suggested by numerical minimization, in billionths.
# A weighted average bounds the minimum for ANY probability weights.
WEIGHTS = {
    "deposited": {20: 17304625, 24: 14129588, 28: 62478218,
                  32: 113902916, 36: 301801129, 44: 490383524},
    "alternating": {16: 206994427, 20: 113260654, 24: 133587022, 44: 546157897},
    "zero": {20: 29044000, 24: 147709105, 28: 86835597,
             32: 201749545, 36: 10299833, 44: 524361921},
    "removed": {16: 210127589, 20: 121226678, 24: 145406330, 44: 523239404},
}


def launch_indices(tree):
    x, y = guides.placements(len(tree.homes))
    return np.flatnonzero(np.maximum(x, y) < 8)


def columns(tree, source):
    """Evolve all 56 sharp inputs and their coherences, with and without a binary meter."""
    model = tree.release(source)
    gates = model.gates(tree)
    for group, g in zip(tree.groups, gates, strict=True):
        ceiling.check_entries(model, group, g)
    q = branches.questions(tree)
    active = launch_indices(tree)
    free = np.zeros((len(q["close"]), len(active)), complex)
    free[active, np.arange(len(active))] = 1
    watched = free.copy()
    effects = []
    end = 11*len(gates)
    for t in range(end+1):
        keep = q["together"] if t == end else q["close"]
        a = free[keep]
        effects.append(a.conj().T @ a)
        watched[~keep] = 0
        if t < end:
            g = gates[t % len(gates)]
            free = g @ free
            watched = g @ watched
    return np.array(effects), watched.conj().T @ watched


def leading(matrix):
    """Use residuals of the entire eigensystem, including the orthogonality error."""
    values, basis = eigh(matrix)
    assert np.linalg.norm(matrix @ basis-basis*values) < 1e-10
    assert np.linalg.norm(basis.conj().T @ basis-np.eye(len(values))) < 1e-10
    v = basis[:, -1]
    return values[-1], v/np.linalg.norm(v)


def rates(effects, v):
    return (v.conj() @ effects @ v).real


def solve(effects, meter, weights):
    """Sandwich the best worst-date rate. Return an explicit maximizing trial."""
    w = np.zeros(len(effects))
    for k, a in weights.items():
        w[k] = a
    assert min(w) >= 0 and w.sum() > 0
    upper, free = leading(np.einsum("t,tij->ij", w/w.sum(), effects))
    lower = rates(effects, free).min()
    assert abs(lower-upper) < 1e-6
    watched, continuous = leading(meter)
    assert abs(rates(meter, continuous)-watched) < 1e-10
    return free, dict(free=round(float(upper), 6), monitored=round(float(watched), 6),
                      same_input=round(float(rates(meter, free)), 6))


def report():
    tree = next(trees.trees())
    line = tree.line()
    result = {}
    for apparatus, h in (("line", line), ("sides", tree)):
        result[apparatus] = {}
        for source in branches.SOURCES:
            effects, meter = columns(h, source)
            weights = WEIGHTS[source] if apparatus == "line" else {len(effects)-1: 1}
            v, bounds = solve(effects, meter, weights)
            entry = dict(**bounds, by_count=np.round(rates(effects, v), 6).tolist())
            if source == "deposited" and apparatus == "line":
                endpoint, _ = ceiling.optimize(line)
                f = rates(effects, endpoint[launch_indices(line)])
                entry["terminal_only"] = np.round(f, 6).tolist()
            result[apparatus][source] = entry
    return result


if __name__ == "__main__":
    result = report()
    records.save("dimer/persistence.json", result)
    for name, settings in result.items():
        for key, row in settings.items():
            print(name, key, row["free"], row["monitored"], row["same_input"])
