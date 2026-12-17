"""One recorded source, independent return counts and two complementary prefixes."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise, product
from math import log

import numpy as np

from . import survey as s

RULER = (582, 583, 580, 568, 756, 759, 757, 765, 762, 763, 760, 676)
ARMS = ((0, 2), (1, 3))
EDGES = ((4, 0), (0, 1), (1, 3), (0, 2))


def ruler():
    src = s.read()
    pilot = [k + s.SHORT for k in RULER]
    assert not set(pilot).intersection(src["line"] + [s.HOMES[-1]])
    raw = json.loads((s.HERE / "sites.json").read_bytes())
    table = {v[0]: v for v in raw["rows"]}
    keys = [k - s.lens.BASE for k in pilot]
    dates = np.array(
        [
            s.lens.assess.record(
                np.frombuffer(bytes.fromhex(table[k][7]), s.stream.ROW)[0]
            )["versions"]
            for k in keys
        ]
    )
    offset = dates - np.array(src["receipts"])
    assert np.all(offset == [0, 0, 0, 0, 4, 4, 4])
    shifts = []
    for chart, u in zip(s.lens.ldc(table)["views"], src["directions"], strict=True):
        assert np.all(np.diff(np.array([chart[h] for h in pilot]), axis=0) == u)
        g = np.array([chart[h] for h in pilot]) - np.array(
            [chart[h] for h in src["line"]]
        )
        assert np.all(g == g[0])
        shifts.append(g[0].tolist())
    order = []
    for a, b in pairwise(keys):
        k = s.lens.links(table[a])[b]
        assert k and k == s.lens.links(table[b])[a]
        order.append(k)
    return {
        "homes": pilot,
        "offset": offset[0].tolist(),
        "placements_shift": shifts,
        "order": order,
        "gates": s.kernel(order),
    }


def branch():
    # Primary E=6,A=0. The conditional zero on its strict service chooses
    # the charge assignment. Never read either work bit in the experiment.
    state = s.dynamics.primary([0, 0, 0, 0, 6], EDGES, [0] * 4)
    mass = defaultdict(F)
    for (w, f, tape), amp in state.items():
        if f[0]:
            continue
        assert w[4] == 5 and not any(f)
        site = w.index(4)
        side = tape[2][2]
        assert side == site % 2 and tape[3][2] == 1 - side
        assert abs(abs(amp) ** 2 - 1 / 16) < 1e-14
        mass[side, site // 2] += F(1, 16)
    assert set(mass.values()) == {F(1, 8)} and sum(mass.values()) == F(1, 2)
    return {key: p * 2 for key, p in mass.items()}


def response():
    # Verify that one more monitored outcome creates a bit for both
    # alternative initial positions, and none when the same pair is empty.
    for edge in ARMS:
        for stocks in ((0, 0), (4, 0), (0, 4)):
            z = s.dynamics.Sector([edge], dict(zip(edge, stocks, strict=True)), [0])
            assert np.allclose(
                abs(z.evolve(1)) ** 2,
                [0.5, 0.5] if sum(stocks) else [1.0],
                rtol=0,
                atol=2e-14,
            )
            if sum(stocks):
                assert abs(abs(z.evolve(2)[1]) ** 2 - 1) < 1e-14


def words(nl, nr, x):
    # At fixed clock stops, the first active record is the primary endpoint.
    # For x changes conditioning on the arm preserves both fair terminal splits.
    n = max(1, nl, nr)
    P = defaultdict(F)
    cover = defaultdict(set)
    for arm, prior in enumerate((1 - x, x)):
        for letters in product((0, 1), repeat=n):
            k = (nl, nr)[arm]
            prefix = (arm, letters[:k])
            P[prefix] += prior / F(2**n)
            cover[prefix].add(letters[k:])
    assert sum(P.values()) == 1
    entropy = -sum(float(p) * log(p) for p in P.values())
    capacity = sum(float(p) * log(len(cover[label])) for label, p in P.items())
    hs = -float(x) * log(x) - float(1 - x) * log(1 - x)
    assert abs(entropy - hs - float((1 - x) * nl + x * nr) * log(2)) < 2e-13
    assert abs(entropy + capacity - hs - n * log(2)) < 2e-13
    return entropy, capacity


def joint():
    arm = branch()
    response()
    slots = 0
    for nl, nr in product(range(6), repeat=2):
        for x in (F(1, 4), F(1, 2), F(3, 4)):
            words(nl, nr, x)
            slots += 1
    tbl = s.paths()
    cuts = {}
    for key, row in tbl["cuts"].items():
        a, b = map(int, key.split("-"))
        if b - a != 6 or not (a < 5 and 7 < b):
            continue
        L, _, R = map(F, row["AC_AB_BD"])
        center = F(a + b, 2)
        # Fitting no coefficients. Test both operations after reversing
        # the central placement. Radius 3 keeps both contacts on support.
        slope = float(R - L) * log(2)
        assert R - L == F(2, 3) * (center - 6)
        cuts[key] = {"weight_left": str(L), "weight_right": str(R), "slope": slope}
    return {
        "manifest": s.stream.PIN,
        "ruler": ruler(),
        "guarded": {str(k): str(w) for k, w in arm.items()},
        "prefix_cases": slots,
        "translated": cuts,
    }


if __name__ == "__main__":
    print(json.dumps(joint(), indent=2))
