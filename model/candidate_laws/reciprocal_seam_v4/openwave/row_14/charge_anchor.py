"""Record a triple charge before the four extra passes and ask it again."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import low_profile as m

f, p = m.f, m.p
AGES = (0, 52, 56, 60, 64, 68, 72, 76, 80)


def prepare(data, base):
    """Do not undo the unequal success weighting of the four physical filters."""
    y = f.fourth_bank(data, f.filtered(data, base))
    step = p.advance(data)
    tag = m.receiver()

    def project(v):
        return (tag @ v.reshape(-1, 5, 6)) / np.sqrt(6)

    history = [project(base)]
    v = y.copy()
    for n in range(max(AGES) + 1):
        if n in AGES:
            history.append(project(v))
        if n < max(AGES):
            step(v, n)
    # Restore the sharp occupancy projections only on terminal copies.
    hits = list(m.outcomes(data, np.hstack(history)))
    assert [name for name, _, _ in hits] == ["N1", "N2", "N3", "P1", "P2", "P3"]
    banks = np.array(
        [[q.conj().T @ q for q in np.hsplit(x, len(history))] for _, x, _ in hits]
    )
    return y, banks


def trial(y, banks, source):
    # The mixed prior is I/6. The intermediate return projects onto AA†,
    # recording no mode label. On reset prepare the prior independently.
    a = np.eye(6) if source is None else banks[source, 0]
    density = a @ a.conj().T / 6
    prob = float(np.trace(y.conj().T @ y @ density).real)
    pair = np.einsum("qtij,ji->tq", banks[:, 1:], density).real
    assert np.min(pair) > 0 and np.max(pair.sum(1)) < prob
    return dict(
        early=float(np.trace(a).real / 6),
        early_and_return=float(np.trace(density).real),
        released=prob,
        joint=pair.tolist(),
    )


def read(mounted=False):
    chart = p.e.m.route(12, mounted)
    prior = Path(f.__file__).with_suffix(".json").read_bytes()
    raw = json.loads(prior)
    assert raw["manifest"] == p.e.m.source(mounted)[0]["manifest_sha256"]
    assert f.ANGLE == raw["angle"] and f.PASSES == 3 and "fourth" in raw
    original = Path(p.__file__).with_suffix(".json").read_bytes()
    assert sha256(original).hexdigest() == raw["protected_sha256"]
    assert all(json.loads(original)[k] == v for k, v in chart.items())
    data, launch = p.layout()
    base = p.prepare(data, launch)[0]
    y, banks = prepare(data, base)
    rows = {}
    for key, group in [
        ("first", banks[[0, 3]]),
        ("pooled", banks.reshape(2, 3, *banks.shape[1:]).sum(1)),
    ]:
        rows[key] = {
            label: trial(y, group, k)
            for label, k in (("N", 0), ("P", 1), ("restart", None))
        }
    return dict(
        manifest=raw["manifest"],
        filtered_sha256=sha256(prior).hexdigest(),
        ages=list(AGES),
        columns=["N", "P"],
        trials=rows,
    )


if __name__ == "__main__":
    p.e.cli(read, __file__)
