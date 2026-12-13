"""Sharp stock records read the conserved contrast after an ignored location mark."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ... import dynamics as d
from ..row_26 import screening


OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12


def trial(edge, high, stock=1):
    a, b = edge
    arm = d.Sector(
        [edge],
        {a: 0 if high else stock, b: stock if high else 0},
        [-int(high) * d.CHARGE_THIRDS[stock]],
    )
    first = arm.evolve(1)
    received = [word[arm.owners.index(b)] == stock for word in arm.words]
    assert len(first) == 2 and sum(received) == 1

    def bank(branches):
        rows = []
        for delay in range(4):
            freq = np.zeros(3)
            for weight, initial in branches:
                v = arm.evolve(delay, initial)
                p = abs(v) ** 2
                q = sum(p[received])
                electric = p @ np.square(np.array(arm.fluxes)[:, 0])
                odd = np.linalg.norm(v - v[arm.swaps[0]]) ** 2 / 4
                freq += weight * np.array([q, electric, odd])
            rows.append([round(t * UNIT) for t in freq])
        return rows

    return dict(
        free=bank([(1, first)]),
        marked=bank(list(zip(abs(first) ** 2, np.eye(2), strict=True))),
    )


def infer(bank, p1, p2):
    """Work shift in units of the sharp high-minus-low gap, using stock alone."""
    c = p2 / (2 * p1) - 1
    denom = 2 * (1 - c - 2 * p1)
    if denom <= 0:
        raise ValueError("Stock meter has no resolved price calibration")
    q = (np.array(bank["marked"])[:, 0] - np.array(bank["free"])[:, 0]) / UNIT
    return (q[0] - 2 * c * q[1] + q[2]) / denom


def run():
    raw = screening.OUT.read_bytes()
    reference = json.loads(raw)
    edges = reference["contacts"]
    assert edges == screening.placement()["contacts"]
    samples = [
        {name: trial(edge, high) for high, name in enumerate(("low", "high"))}
        for edge in edges
    ]
    assert all(t == samples[0] for t in samples)
    return dict(
        screening_sha256=sha256(raw).hexdigest(),
        contacts=edges,
        unit=UNIT,
        counts=[1, 2, 3, 4],
        columns=["stock_at_receiver", "electric_square", "odd"],
        each=samples[0],
        neutral_first_low=trial(edges[0], 0, 4),
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    raw = run()
    if args.write:
        OUT.write_text(json.dumps(raw, indent=2) + "\n")
    if args.verify or not args.write:
        assert raw == json.loads(OUT.read_bytes())
        r = json.loads(screening.OUT.read_bytes())
        for name, bank in raw["each"].items():
            rate = [row[0] / r["unit"] for row in r["each"]["low"]]
            print(name, infer(bank, *rate[1:]))
