"""Mean return at V with a single missed or ignored inspection."""

from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from ..row_27 import aperture_delay as aperture
from . import matched_sources as matched

OUT = Path(__file__).with_suffix(".json")
ORDERS = tuple(permutations((1, 2, 3)))
SPLIT = 18
ARMS = {"selected": 1 / 18, "blank": 0, "remaining": -1 / 9}


def registration():
    reg = matched.n.reg
    record = json.loads(reg.OUT.read_bytes())
    reg.verify(record)
    names = json.loads(matched.n.OUT.read_bytes())["holders"]
    homes = [names[x] for x in "IGH"] + [aperture.V]
    edges = list(zip(homes[:-1], homes[1:], strict=True))
    data = json.loads(aperture.OUT.read_bytes())
    assert data["manifest_sha256"] == reg.DIGEST
    assert aperture.EDGES[-1] == edges[-1]
    g = record["records"][-1]
    assert g["offset"] == homes[1]
    ranks = {s["neighbour"]: [s["rank"], s["reverse"]] for s in g["slots"]}
    priorities = [
        ranks[homes[0]],
        ranks[homes[2]],
        data["priority_forward_reverse"][-1],
    ]
    assert priorities == [[9, 9], [11, 11], [35, 35]]
    return homes, edges, priorities


def ordered_gate():
    """Regular representation. Every transfer past the hole preserves order."""
    homes, edges, _ = registration()
    s = Sector(edges, dict(zip(homes, (1, 2, 3, 0), strict=True)), (0, 0, 0))
    assert s.layers == ((0,), (1,), (2,))
    words = [tuple(w[s.owners.index(i)] for i in homes) for w in s.words]
    ids = [words.index(w[:v] + (0,) + w[v:]) for v in range(4) for w in ORDERS]
    u = np.column_stack([s.evolve(3, e) for e in np.eye(24)])
    return u[np.ix_(ids, ids)]


def weight(z):
    # Normalized trace of the relative permutation in the prepared triple.
    moments = {0: 1, 2: 1 / 3, 3: 1 / 9 - 2 * z}
    return np.array(
        [
            [
                moments[sum(i != j for i, j in zip(a, b, strict=True))] / 6
                for a in ORDERS
            ]
            for b in ORDERS
        ]
    )


def readings(u):
    """Finite sum of survival operators, doubled to 512 sweeps."""
    unit = np.eye(24)
    p = unit[:, SPLIT:]
    q = unit - p @ p.T
    miss = q @ u
    future = unit
    tail = miss
    for _ in range(9):
        future = future + tail.conj().T @ future @ tail
        tail = tail @ tail
    assert np.linalg.norm(tail) ** 2 < 1e-17
    certain = p.T @ future @ p
    stops = {"every": 3 * certain}
    for j in range(1, 4):
        arrived = u @ p
        yes = arrived[SPLIT:]
        stops[f"first_{3 * j}"] = yes.conj().T @ yes
        if j <= 2:
            stops[f"omit_{3 * j}"] = 3 * (
                certain + arrived.conj().T @ (future - q @ future @ q) @ arrived
            )
            stops[f"ignore_{3 * j}"] = 3 * (certain + yes.conj().T @ certain @ yes)
        p = q @ arrived
    return stops


def report():
    homes, _, priorities = registration()
    raw = readings(ordered_gate())

    def record(w):
        return {k: round(float(np.trace(w @ op).real), 11) for k, op in raw.items()}

    held = json.loads(matched.OUT.read_bytes())
    assert held["manifest_sha256"] == matched.n.reg.DIGEST
    derivative = weight(1) - weight(0)
    return dict(
        release=matched.n.reg.RELEASE,
        manifest_sha256=matched.n.reg.DIGEST,
        scope="Transferred local preparation. Simulated first returns on V's continuing record.",
        homes=dict(zip("IGHV", homes, strict=True)),
        reciprocal_priorities=priorities,
        first="Hit frequency on the indicated write with all inspections",
        mean="Writes to first accepted vacancy, including stays and waits",
        arms={k: record(weight(z)) for k, z in ARMS.items()},
        slopes_per_switch=record(derivative),
        predicted_high_minus_low={
            k: record(float(Fraction(v["high_minus_low"]["switch"][0])) * derivative)
            for k, v in held["trials"].items()
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
