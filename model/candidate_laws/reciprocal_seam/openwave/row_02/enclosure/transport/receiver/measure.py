"""Can a sender restore both stocks and still change a distant return?"""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ..receipts import check_readings
from ......electric import repair_terms, swap_term
from .....row_04.equal_visit import acquire
from .....row_13.released_field.complete_sphere import Meter

OUT = Path(__file__).with_name("readings.json")
SOURCE, PAIR = (5, 21), (14, 32)
COLOURS = [7, 23, 24, 15, 29, 35]
AGES = (0, 1, 3, 4, 9, 150, 1024)


def source(sign):
    x = swap_term(*((5, 4) if sign == 1 else (4, 5)))
    y = swap_term(x.left, x.right)
    assert x.flux == 3 * sign == -y.flux
    assert (y.left, y.right) == ((5, 4) if sign == 1 else (4, 5))
    return x.flux


def receiver(sign):
    birth = repair_terms(*((6, 0) if sign == 1 else (0, 6)))
    for coin in (0, 1):
        group = [t for t in birth if t.collar[0] == coin]
        assert {t.flux for t in group} == {0, 3 * sign}
        assert len(group) == 2 and sum(t.amplitude for t in group) == 0
        assert all(2 * abs(t.amplitude) == 1 for t in group)
    # Direct inverse on the sharp stay word or a copied address.
    weights = [
        float(sum(abs(t.amplitude) ** 2 for t in birth if t.flux == d))
        for d in (0, 3 * sign)
    ]
    stay, move = weights
    copy = stay**2 + move**2
    controls = dict(
        no_opening=dict(X=stay, Y=stay),
        copied_address=dict(X=copy, Y=copy),
        moved_before_return=move,
        moved_without_opening=0,
    )
    return 3 * sign, controls


def launch(chart, c, i, j, write):
    # Exact pulse minus idle. Start with identical static gradients.
    e = np.full(len(chart.seams), F(0), object)
    b = np.full(chart.faces, F(0), object)
    w = np.array(chart.areas, dtype=object)
    e[i] = F(write)
    first = []
    for n in range(4):
        b -= (c.T @ e) / (3 * w)
        e += (c @ b) * F(1, 3)
        if n == 0:
            e[i] -= write
            bill = (e @ e + b @ (w * b) - b @ (c.T @ e) / 3) / 36
            assert bill == F(11, 180)
        first.append(e[j])
    assert first == [0, 0, 0, F(write, 3) * F(2, 528525)]
    return list(map(str, first)), str(bill)


def read(z):
    # X uses the ordinary inverse. Y inserts -i on move before inversion.
    return dict(X=round(float(1 + z.real) / 2, 10), Y=round(float(1 + z.imag) / 2, 10))


def reversal(cases):
    # Only rounded detector probabilities enter the price estimator.
    def contrast(key, n, name, trial):
        row = cases[key]["ages"][str(n)]
        x = (row if trial == "field" else row[trial])[name]
        return complex(2 * x["X"] - 1, 2 * x["Y"] - 1)

    results = {}
    for trial in ("field", "only_32", "both"):
        first = contrast("5-14", 1, "idle", trial) / contrast("21-32", 1, "idle", trial)
        delta = -1.5 * np.angle(first)
        predicted = np.exp(-6j * delta)
        held = []
        for a, b in (("5-14", "21-32"), ("21-14", "5-32")):
            for name in ("idle", "pulse"):
                observed = contrast(a, 9, name, trial) / contrast(b, 9, name, trial)
                assert abs(observed - predicted) < 4e-9
                held.append(round(float(np.angle(observed)), 8) or 0.0)
        results[trial] = dict(
            difference=round(float(delta), 8) or 0.0, held_angles=held
        )
    return results


def waves(c, area, i, j):
    u, d, _ = np.linalg.svd(c / np.sqrt(area), full_matrices=False)
    assert d[-1] < 1e-12 and d[-2] > 1e-6
    k = d[:-1] ** 2
    nu = np.sqrt(k * (1 - k / 36))
    r = 1 - k / 18 - 1j * nu / 3
    a, b = u[[i, j], :-1] / (2 * np.sqrt(nu))
    pulse = (r - 1) * a
    assert abs(nu @ abs(pulse) ** 2 - 11 / 180) < 1e-12
    return pulse, b, r


def run(mounted=False):
    chart, C, area, _, _, digest = acquire.chart(1, mounted)
    i, j = [chart.seams.index(k) for k in (SOURCE, PAIR)]
    c = C.toarray()
    meter = Meter(nx.Graph(chart.seams))
    pulse, b, r = waves(c, area, i, j)
    # Stationary charge differences in OW-02 units, sum of squared links /36.
    prices = [[meter.work((COLOURS, [a, h])) / 2 for h in PAIR] for a in SOURCE]
    cases = {}
    for ia, sender in enumerate(SOURCE):
        sa = 1 - 2 * ia
        first, bill = launch(chart, c.astype(int).astype(object), i, j, source(sa))
        for ib, home in enumerate(PAIR):
            sb = 1 - 2 * ib
            write, controls = receiver(sb)
            assert controls == receiver(-sb)[1]
            gap = prices[ia][1 - ib] - prices[ia][ib]
            readings = {}
            for n in AGES:
                rot = r**n
                # Moved versus stayed. The inverse removes the receiver write.
                quiet = np.exp(
                    np.sum(abs(b) ** 2 * (rot - 1)) - 1j * n * float(gap) / 3
                )
                angle = 2 * np.vdot(rot * (sa * pulse), (rot - 1) * (sb * b)).imag
                driven = quiet * np.exp(1j * angle)
                entry = dict(
                    idle=read(quiet),
                    pulse=read(driven),
                    shift=round(float(angle), 12) or 0.0,
                )
                if n in (1, 9):
                    # Hypothetical material prices, in field work units.
                    # Price only the lower at 32. Then price it at both sites.
                    for key, costs in (
                        ("only_32", [0, F(1, 12)]),
                        ("both", [F(1, 12), F(1, 12)]),
                    ):
                        delta = costs[1 - ib] - costs[ib]
                        turn = np.exp(-1j * n * float(delta) / 3)
                        entry[key] = dict(
                            idle=read(quiet * turn), pulse=read(driven * turn)
                        )
                readings[str(n)] = entry
            cases[f"{sender}-{home}"] = dict(
                source_writes=[3 * sa, -3 * sa],
                first_fields=first,
                receiver_write=write,
                stationary_gap=str(gap),
                first_phase=str(-write * sum(map(F, first)) / 54),
                ages=readings,
            )
    return dict(
        release=acquire.native.RELEASE,
        level=1,
        seed=2026120113,
        manifest_sha256=acquire.PINS[0],
        bundle_manifest_sha256=acquire.PIN,
        archive_sha256=digest,
        contacts=[list(SOURCE), list(PAIR)],
        colours=COLOURS,
        prices=[list(map(str, row)) for row in prices],
        pulse_work=bill,
        shift_bound=round(
            float(2 * abs(np.vdot(pulse, b).imag) + 2 * sum(abs(pulse * b))), 10
        ),
        controls=controls,
        reversal=reversal(cases),
        cases=cases,
        absolute_price=None,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    data = run(args.mounted)
    if args.write:
        OUT.write_text(json.dumps(data, indent=2) + "\n")
    check_readings(data, json.loads(OUT.read_bytes()), 2e-8)
    print("Verified four placements and matched incident and idle fields.")
