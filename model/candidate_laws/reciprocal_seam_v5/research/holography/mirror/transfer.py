"""Move the thirteen observed contrasts to other registered guides, with no phase fit there."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np
from flint import arb, ctx

from ..receivers.stream import digest
from . import phase
from .check import load

HERE = Path(__file__).resolve().parent


def reconstruct(counts):
    with ctx.workprec(160):
        q = np.array([arb(t) / phase.SAMPLES for t in counts], dtype=object)
        p, h = 2 * q[9:11] - q[11:13]
        estimates = phase.enclosure(q[:9].reshape(3, 3), p, h)
        a, b, z = [complex(estimates[k].mid()) for k in ("one_stay", "one_swap", "two")]
        return a, b, z / abs(z)


def series(gates, horizon, launch, gate, passive=False):
    a, b, z = gate
    if passive:
        z = a * a - b * b
    configs = list(combinations(range(7), len(launch)))
    n = len(configs)
    initial = np.zeros(n)
    initial[configs.index(launch)] = 1
    stages = []
    for layer in gates:
        u = np.eye(n, dtype=complex)
        for i, j in layer:
            m = np.eye(n, dtype=complex)
            for ix, w in enumerate(configs):
                if i in w and j in w:
                    m[ix, ix] = z
                elif (i in w) != (j in w):
                    k = configs.index(
                        tuple(sorted(i if e == j else j if e == i else e for e in w))
                    )
                    m[ix, ix] = a
                    m[ix, k] = b
                    if ix < k:
                        initial[ix] = initial[k] = (initial[ix] + initial[k]) / 2
            u = m @ u
        assert np.max(abs(u.conj().T @ u - np.eye(n))) < 1e-13
        stages.append(u)
    u = np.eye(n, dtype=complex)
    results = []
    for t in range(horizon + 1):
        results.append(abs(u) ** 2 @ initial)
        u = stages[t % len(stages)] @ u
    return np.array(results)


def evaluate(folder):
    path = Path(folder)
    files = ("registration.json", "open.json", "stops.json")
    pins = {f: digest(path / f) for f in files}
    reg, mask, raw = (json.loads((path / f).read_text()) for f in files)
    assert (
        raw["open"] == pins["open.json"] and reg["campaign"] == "20261216-v5-r13952-02"
    )
    gate = reconstruct(load("primary_train")["thirteen"])
    demarcation = 0.00055
    rate = 2 * mask["tests"] * np.exp(-2 * mask["n"] * demarcation**2)
    assert rate < 0.001
    rows = []
    for route, panel, hits in zip(
        reg["paths"], mask["cases"], raw["cases"], strict=True
    ):
        layer = [[route["edges"][k] for k in group] for group in route["layers"]]
        assert layer == panel["gates"]
        buffers = {}
        for name, launch in (
            ("local", (0,)),
            ("far", (6,)),
            ("pair", (0, 6)),
            ("secondPair", (0, 6)),
        ):
            expected = np.array(hits[name], float)[1:] / mask["n"]
            y = series(layer, mask["horizon"], launch, gate)[1:]
            dev = abs(y - expected)
            record = {
                "comparisons": int(dev.size),
                "max_error": float(dev.max()),
                "misses": int((dev > demarcation).sum()),
            }
            if len(launch) == 2:
                alt = series(layer, mask["horizon"], launch, gate, True)[1:]
                record["passive_misses"] = int(
                    (abs(alt - expected) > demarcation).sum()
                )
                record["passive_max_error"] = float(abs(alt - expected).max())
            buffers[name] = record
        rows.append(
            {
                "sites": route["sites"],
                "level": route["level"],
                "manifest_sha256": route["manifest"],
                "comparisons": buffers,
            }
        )
    values = [c for row in rows for c in row["comparisons"].values()]
    return {
        "files": pins,
        "shots": mask["n"],
        "threshold": demarcation,
        "sampling_union_bound": float(rate),
        "gates": [[z.real, z.imag] for z in gate],
        "comparisons": sum(z["comparisons"] for z in values),
        "misses": sum(z["misses"] for z in values),
        "max_error": max(z["max_error"] for z in values),
        "pair_comparisons": sum(
            z["comparisons"] for z in values if "passive_misses" in z
        ),
        "passive_misses": sum(z.get("passive_misses", 0) for z in values),
        "routes": rows,
    }


if __name__ == "__main__":
    import sys

    res = evaluate(sys.argv[1])
    print({k: v for k, v in res.items() if k != "routes"})
    (HERE / "transfer.json").write_text(json.dumps(res, indent=2) + "\n")
