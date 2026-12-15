"""Native work between like matchings. Each repeat uses a fresh launch."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...dynamics import Sector
from ..row_19 import shared_pointer as pointer
from ..row_23 import turn_scale
from . import (
    joint_regions as jr,
    mechanical_wall as wall,
    one_visit,
    rim_information as rim,
)

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
CORE = (1, 2, 3, 4)


def turn(q, edges, angle=np.pi / 4):
    for i in edges:
        q = rim.transform(q, i, i + 1, angle)
    return q


def probes():
    ref = jr.prepare(6)
    yield "reference", ref
    for label, sign in (("sum", 1), ("difference", -1)):
        yield label, pointer.pointer(ref, wall.WORDS, (1, 3), sign)[1]
    yield "mixture", pointer.pointer(ref, wall.WORDS, (1, 3), 1, False)[1]
    for label, t in (("increase", 1 / 12), ("decrease", -1 / 12)):
        start, post = rim.release(t)
        yield label, post
        yield label + "_early", start
    for label, sign in (("moving+", 1), ("moving-", -1)):
        v = np.zeros(729, complex)
        v[[81, 9]] = np.array([1, 1j * sign]) / np.sqrt(2)
        yield label, np.outer(v, v.conj())


def repeat(q, i):
    """Measure one site twice in the same basis, summing all first outcomes."""
    rho = jr.marginal(q, (i, i + 1))
    u = (np.eye(9) + 1j * np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]) / (1 + 1j)
    rates = []
    for basis in one_visit.bases():
        ans = 0
        for ray in basis.T:
            p = np.kron(np.outer(ray, ray.conj()), np.eye(3))
            branch = p @ u @ p
            ans += np.trace(branch @ rho @ branch.conj().T).real
        rates.append(ans)
    return rates


def endpoints(q):
    return [repeat(q, i) for i in (1, 3)]


def record(q):
    left = turn(q, wall.A)
    right = turn(left, [2])
    all_b = turn(left, wall.B)
    third = turn(all_b, wall.A)
    read = dict(
        before=endpoints(q),
        after=endpoints(right),
        six_live=endpoints(all_b),
        exterior_first=[repeat(left, i) for i in (0, 4)],
        exterior_last=[repeat(third, i) for i in (0, 4)],
        middle=repeat(left, 2),
    )
    return {
        key: np.rint(UNIT * np.array(rates)).astype(int).tolist()
        for key, rates in read.items()
    }


def work(row, key="after"):
    measured = np.array(row["before"]) - np.array(row[key])
    return 4 * measured.mean(axis=1).sum() / UNIT


def pressure(row, six_live=False):
    pa, pc = 3 - 4 * np.array(row["before"]).mean(axis=1) / UNIT
    pb = 3 - 4 * np.mean(row["middle"]) / UNIT
    if six_live:
        d1 = 6 - np.sum(row["exterior_first"]) / UNIT
        d3 = 6 - np.sum(row["exterior_last"]) / UNIT
        return work(row, "six_live") / 2 + pb + d3 - d1 / 2 - pa
    return work(row) + pb + (pc - pa) / 2


def calibrate(path):
    """Single active bridge. Stocks in physical path order, unused sites vacant."""
    rows = {}
    edge = tuple(path[1:3])
    for stocks in [(1, 1, 0, 1, 5), (5, 1, 0, 1, 1), (0, 1, 5, 1, 1)]:
        cuts = np.cumsum([CHARGE_THIRDS[i] for i in stocks])
        assert cuts[-1] == 0
        sector = Sector([edge], dict(zip(edge, stocks[1:3], strict=True)), [cuts[1]])
        field, changed = [row[0] for row in sector.fluxes]
        d = changed**2 - field**2
        v = sector.evolve(1)
        # Flipped order read on one trial, signed full exchange on another.
        raw = [1, abs(v[1]) ** 2, np.vdot(v, v[sector.swaps[0]]).real]
        rows[str(d)] = np.rint(UNIT * np.array(raw)).astype(int).tolist()
    interval = turn_scale.infer(rows)
    return dict(path=path, rows=rows, g=list(interval["g"]), chi=list(interval["chi"]))


def report():
    old = rim.OUT.read_bytes()
    chart = json.loads(old)["chart"]
    ids = chart["holders"]
    paths = [ids[:5], ids[1:], ids[:0:-1]]
    return dict(
        chart=chart,
        denominator=UNIT,
        rim_sha256=sha256(old).hexdigest(),
        calibrations=[calibrate(x) for x in paths],
        axes="Repeat probabilities on links 12 and 34, four bases each. Middle uses 23 alone. Six live includes 01 and 45 in B. Exterior repeats at first and second B are on 01 and 45.",
        stops={label: record(q) for label, q in probes()},
    )


if __name__ == "__main__":
    data = report()
    OUT.write_text(json.dumps(data, indent=2) + "\n")
    for name, row in data["stops"].items():
        print(
            name,
            round(pressure(row), 10),
            *[round(work(row, k), 10) for k in ("after", "six_live")],
        )
