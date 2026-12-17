"""Check the forecast on the full native sectors with independent detector draws."""

import json

import numpy as np
from scipy.linalg import expm

from ..echo import acquire
from . import design

HERE = design.HERE
RAD = 0.000003
TRIALS = 1 << 40


def native(reg, index, fields, row):
    """Independently construct the 15 post-hit words and the phase-correct return."""
    sites = reg["sites"]
    sender = row["sender"]
    a = sites.index(sender)
    active = [
        tuple(sites.index(j) for j in reg["order"][k][1:]) for k in reg["trees"][index]
    ]
    flux = [fields[k] for k in reg["trees"][index]]
    tag, bg = acquire.LABELS[row["contrast"]]
    word = [bg] * 15
    word[a] = tag
    [((after, links, _), q)] = acquire.law.primary(word, active, flux).items()
    assert q == 1 and after == tuple(word) and links == tuple(flux)
    sector = acquire.law.Sector(active, dict(enumerate(word)), links)
    assert len(sector.words) == 15
    perm = [r.index(tag) for r in sector.words]
    assert sorted(perm) == list(range(15))
    idx = np.argsort(perm)
    gates = [
        expm(-1j * sector._generator(layer))[np.ix_(idx, idx)]
        for layer in sector.layers
    ]
    phase = next(
        n
        for n, layer in enumerate(sector.layers, 1)
        if any(a in active[k] for k in layer)
    )
    assert phase == row["layer"] and len(gates) == row["period"]
    U = np.linalg.multi_dot((gates[phase:] + gates[:phase])[::-1])
    state = gates[phase - 1][:, a]
    for i, n in enumerate(row["local_hit_waits"]):
        p = abs(np.linalg.matrix_power(U, n)[i] @ state) ** 2
        assert p >= row["hit_lower"]
    return U


def distribution(factors):
    p = np.ones(1)
    for m, x, y, z in factors:
        t = np.zeros(m + 2)
        t[0], t[m], t[m + 1] = x, y, z
        p = np.convolve(p, t)
    assert abs(p.sum() - 1) < 1e-12 and p.min() >= 0
    return p / p.sum()


def reference(U, w, prob, gate):
    """Mix the observed post-hit choices, project at 1119, sum all delays."""
    Q = np.linalg.matrix_power(U, 5)
    x = Q @ np.diag(w[15:]) @ Q.conj().T
    y = Q @ np.diag(w[:15]) @ Q.conj().T
    x[gate, :gate] = x[:gate, gate] = 0
    x[gate, gate + 1 :] = x[gate + 1 :, gate] = 0
    start = x + y
    start /= start.trace().real
    out = np.zeros_like(start)
    for p in prob:
        out += p * start
        start = U @ start @ U.conj().T
    return out


def read():
    rng = np.random.default_rng(2026121723)
    reg, fields = acquire.setup()
    predictions = json.loads((HERE / "prediction.json").read_bytes())
    delays = iter(json.loads((HERE / "wait.json").read_bytes()))
    for name, h in json.loads((HERE / "seal.json").read_bytes()).items():
        assert design.digest(HERE / name) == h
    results = []
    worst = 0
    for case in predictions["cases"]:
        for run in case["runs"]:
            U = native(reg, case["tree"], fields[case["field"]], run)
            pos = reg["sites"].index(run["sender"])
            prob = distribution(next(delays))
            assert len(prob) - 1 == run["max_wait"]
            for i, stage in enumerate(run["preparations"]):
                ref = reference(U, stage["weights"], prob, reg["sites"].index(1119))
                spectrum, V = np.linalg.eigh(ref)
                assert min(spectrum) > 0.06
                M = (
                    V * np.exp(-1j * stage["duration"] * np.log(spectrum))
                ) @ V.conj().T
                B = M @ U.conj().T
                error = np.linalg.norm(B - np.eye(15) * np.trace(B) / 15, 2)
                assert error < 1e-8
                worst = max(worst, error)
                line = U[pos].copy()
                line[pos] *= 1j
                p = (line @ ref @ line.conj()).real
                assert abs(p - stage["plus"]) < 1e-10
                n = int(rng.binomial(TRIALS, p))
                alt = run["preparations"][1 - i]
                results.append(
                    [n, stage["plus"], stage["minus"], alt["plus"], stage["bare"]]
                )
    assert next(delays, None) is None
    gaps = [abs(n / TRIALS - np.array(v)) for n, *v in results]
    passed = np.sum(np.array(gaps) < RAD, axis=0).tolist()
    assert worst < 1e-8 and passed == [72, 0, 0, 0]
    return {
        "seed": 2026121723,
        "copies": TRIALS,
        "radius": RAD,
        "modular_error_below": 1e-8,
        "columns": ["yes", "predicted", "conjugate", "other_reference", "no_pulse"],
        "passed": passed,
        "max_error": float(max(row[0] for row in gaps)),
        "rows": results,
    }


if __name__ == "__main__":
    (HERE / "check.json").write_text(json.dumps(read(), indent=2) + "\n")
