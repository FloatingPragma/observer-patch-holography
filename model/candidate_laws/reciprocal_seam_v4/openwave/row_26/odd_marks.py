"""Calibrate complete odd-event refinements in a one-marker comparison."""

from hashlib import sha256
import json
from pathlib import Path
import numpy as np

from . import end_dark as d
from . import shell_signs as s

OUT = Path(__file__).with_suffix(".json")
UNIT = s.UNIT
# Distinct requests in the local eight-slot experiment. 0-based links.
SLOTS = [(0, None), (1, 0), (2, None), (1, 2), (3, 2), (3, None)]
EXPAND = [0, 0, 1, 2, 3, 2, 4, 5]


def temporary():
    # Single-marker restrictions of a terminal pair and an optional
    # isolated opening. Common electric factors cancel.
    vectors = np.diff(d.E, axis=0) / np.sqrt(2)
    for i, first in SLOTS:
        op = d.E
        if first is not None:
            v = vectors[first]
            op = d.E - (1 + 1j) * np.outer(v, v.conj())
        yield op, op.conj().T @ vectors[i]


def probe(rho, pair, op, change):
    """Keep a spectator's colour-2 report and both leader outcomes."""
    seen = op @ rho @ op.conj().T
    dirs = [pair, pair + 1]
    others = [x for x in range(5) if x not in dirs]
    spectator = others[len(others) // 2]
    # Use 481 for the explicit first-contact control.
    if pair == 0:
        spectator = 2
    # Joint two-colour density on the measured pair for each flag.
    pair_states = np.zeros((2, 9, 9), complex)
    pair_states[0][np.ix_([3, 1], [3, 1])] = seen[np.ix_(dirs, dirs)]
    for k in others:
        pair_states[int(k == spectator), 0, 0] += seen[k, k]
    table = np.stack(
        [
            np.einsum("jk,ikj->i", q, pair_states).real
            for q in (np.eye(9) - change, change)
        ],
        axis=1,
    )
    recovered = 4 * table[:, 1] - table.sum(axis=1)
    return spectator, table, recovered


def read():
    ref, _, layers, _ = d.t.j.prepare()
    a, _ = d.marker(layers)
    plus, minus = d.stationary(a)
    ops = list(temporary())
    arms = dict(identity=d.E / 5, plus=plus, minus=minus)
    for i, (_, v) in enumerate(ops):
        arms[f"bright_{i}"] = np.outer(v, v.conj())
    change = d.t.c.effects()[0, :, 0, :, 1].sum(axis=1).mean(axis=0)
    embed = np.eye(243)[:, d.POSITIONS]
    trials = {}
    for name, rho in arms.items():
        results = [
            probe(rho, link, g, change)
            for (link, _), (g, _) in zip(SLOTS, ops, strict=True)
        ]
        spectator, report, recovered = map(np.array, zip(*results, strict=True))
        direct = d.t.reg.channels(embed @ rho @ embed.T)[:, -3:].sum(axis=1)
        assert abs(direct - recovered.sum(axis=1)[EXPAND]).max() < 1e-13
        trials[name] = dict(odd=s.pack(recovered.sum(axis=1)))
        if name in ("identity", "plus", "minus"):
            trials[name].update(joint=s.pack(report), marked_odd=s.pack(recovered))
    # Full reference, separate from the five-colour-position calibrator.
    ref_odd = d.t.reg.channels(ref)[:, -3:].sum(axis=1)
    assert abs(ref_odd - 1 / 3).max() < 1e-12
    return dict(
        chart=json.loads(d.t.j.OUT.read_bytes())["chart"],
        reference_sha256=sha256(d.t.j.WITNESS.read_bytes()).hexdigest(),
        unit=UNIT,
        slots=[list(pair) for pair in SLOTS],
        order=EXPAND,
        spectator=spectator.tolist(),
        flag=["no", "yes"],
        leader=["same", "changed"],
        trials=trials,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
