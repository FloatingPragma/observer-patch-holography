"""How sensitive are the 255 reply signs to a prescribed two-turn clock change?"""

import json
import numpy as np
from . import packet, relay
from ..compass import late

HERE = relay.HERE


def rates(row, cost, beta):
    slot = row["reset"] - late.FIRST
    if slot < 0 or slot + 2 > len(cost):
        raise ValueError("no source at preceding closes")
    return 1 / (1 + beta * cost[slot : slot + 2])


def panel(rows):
    fixed = []
    aligned = []
    for beta in (1e-5, 1e-4, 1e-3, 0.01, 0.1):
        d = [relay.bound(r, rates(r, cost, beta)) for r, cost in rows]
        for name, values in (("common", fixed), ("phase_aligned", aligned)):
            # For independent trials the squared overlaps multiply.
            sq = np.array([x[name] ** 2 for x in d])
            values.append(float(np.sqrt(-np.expm1(np.sum(np.log1p(-sq))))))
    return dict(n=len(rows), common=fixed, phase_aligned=aligned)


def report():
    summary = relay.report()
    data = json.loads((HERE / "relay.json").read_bytes())
    hashes = json.loads((late.ROOT / "hashes.json").read_bytes())
    panels = {}
    all_rows = []
    for key, v in data["starts"].items():
        path = late.ROOT / (key + ".npz")
        if packet.archive.digest(path) != hashes["reports"][path.name]:
            raise ValueError("unverified source")
        with np.load(path) as f:
            cost = np.sum(f["signal"] ** 2, axis=1) / 12
        rows = [r for r in v["emissions"] if r["reason"] == "read"]
        identified = [(r, cost) for r in rows]
        panels[key] = panel(identified)
        all_rows.extend(identified)
    return dict(
        source=summary["source"],
        calibration=packet.archive.digest(late.ROOT / "hashes.json"),
        beta=[1e-5, 1e-4, 1e-3, 0.01, 0.1],
        individual=panels,
        pooled=panel(all_rows),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
