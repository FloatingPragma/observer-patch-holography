"""Fractional charge and finite separating work, energy offsets and neutral controls."""

from ....reciprocal_seam.electric import swap_term
from ...source import check_chart
from ...dynamics import Sector
from ..contact_price.read import decode
from ..free_records.box import cli
from ..tie_code.path import path
from ..tie_code.study import signed, source

WIDTHS = (1, 2, 4, 8, 16)


def gap(route, block, h):
    # Stop any free evolution before booking the next whole swap. The phase
    # readout uses separate sharp calibration copies for each intermediate link.
    bill = 0.0
    readings = []
    start = len(route) - 10
    for n in range(1, max(WIDTHS) + 1):
        f = h
        for i, tag in enumerate(block):
            a, b = route[start - n + i : start - n + i + 2]
            trial = Sector(((a, b),), {a: 0, b: tag}, (f,))
            v = trial.evolve(1)
            p = float(abs(v[1]) ** 2)
            odd = float(abs(v[0] - v[1]) ** 2 / 2)
            bill += decode(p, odd)
            step = swap_term(0, tag, f)
            assert (step.left, step.right) == (tag, 0)
            f = step.flux
            assert (f,) == trial.fluxes[1]
        if n in WIDTHS:
            readings.append(dict(added=n, gap_link=int(f), phase=bill))
    return readings


def decay(tag):
    s = Sector(((16, 12), (0, 16)), {0: 0, 16: tag, 12: 5}, (0, 0))
    reports = []
    for n in (0, 1, 2, 3, 4, 8):
        prob = s.distribution(n)
        lower = [
            float(sum(p for w, p in prob.items() if w[s.owners.index(i)] == 5))
            for i in (0, 16, 12)
        ]
        joint = float(
            sum(
                p
                for w, p in prob.items()
                if w[s.owners.index(0)] == 5 and w[s.owners.index(12)] == 4
            )
        )
        reports.append(dict(count=n, lower=lower, negative_and_neutral=joint))
    return reports


def offsets():
    # Constant per upper and constant per occupied site are both identity
    # terms on this compensated preparation, in all reachable orders.
    counts = {}
    for p in (0, 1):
        pairs = {
            (len(w), w.count(4), len(w) + 1, w.count(4) + int(p == 0))
            for w in signed(p)
        }
        assert len(pairs) == 1
        n, u, total, complete = pairs.pop()
        counts["NP"[p]] = dict(nine=[n, u], all=[total, complete])
    return counts


def read(mounted=False):
    chart, _ = source(mounted)
    first = check_chart(mounted)
    seats, leg = path(mounted)
    route = seats + [leg]
    blocks = {"C": (1,), "CCL": (1, 2, 5), "CCU": (1, 2, 4), "CCCL": (1, 2, 3, 5)}
    price = {
        str(h): {name: gap(route, block, h) for name, block in blocks.items()}
        for h in (0, -1)
    }
    return dict(
        level1=first["manifest_sha256"],
        level202=chart["manifest_sha256"],
        owners=route[-26:],
        prices=price,
        offset_counts=offsets(),
        reference_step=int(swap_term(0, 5).flux),
        neutral_present=decay(4),
        vacant=decay(0),
    )


if __name__ == "__main__":
    cli(read, __file__)
