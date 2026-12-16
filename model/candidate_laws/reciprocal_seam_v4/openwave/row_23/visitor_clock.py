"""Can a charged visitor measure a conserved score on moving releases?"""

import json
from pathlib import Path

import numpy as np

from ..row_26 import probe_guide as pg
from . import neutral_balance as n

OUT = Path(__file__).with_suffix(".json")
WORDS = ("004044", "040404")
PILOTS = ("000", "004", "040")


def prefix(cut):
    return (n.B if cut % 2 else n.ID) @ np.linalg.matrix_power(n.F, cut // 2)


def overlaps(j, cut):
    a, b = j - 2, j - 1
    if a % 2 == cut % 2:
        a, b = b, a
    o = n.pull(prefix(cut), n.T[a].conj().T @ n.T[b].conj().T)
    return np.stack([(o + o.conj().T) / 2, (o - o.conj().T) / (2j)])


def charge(sheet, site):
    """Read either guest at its second contact. Keep both successes and misses."""
    raw = []
    for label in (1, 5):
        sector, calendar, x, positions = pg.open_guide(sheet, [site], [label])
        start = next(i for i, row in enumerate(calendar) if (site, 0) in row)
        cut = 1 + sum(site in pair for row in calendar[:start] for pair in row)
        gates = pg.gates(sector)
        assert len(gates) == 3
        for t in range(start + 4):
            x = pg.advance(gates[t % 3], x)
        raw.append(pg.effect(x, positions[:, -1] == label))
    return cut, np.array(raw)


def calibrate(sheet, site):
    cut, raw = charge(sheet, site)
    back = prefix(cut).conj().T
    pilots = []
    for code in PILOTS:
        triple = tuple(map(int, code))
        k = next(i for i, w in enumerate(n.WORDS) if w[site - 2 : site + 1] == triple)
        v = back[:, k]
        pilots.append([1, *(v.conj() @ raw @ v).real])
    gains = np.linalg.solve(pilots, [0, 1, 1.5])
    assert abs(gains[1]) + abs(gains[2]) < 31
    w = gains[0] * n.ID + gains[1] * raw[0] + gains[2] * raw[1]
    x, y = overlaps(site, cut)
    np.testing.assert_allclose(w, n.ID + y - x, atol=1e-12, rtol=0)
    return cut, gains, raw, np.array(pilots)[:, 1:]


def side(wing, core, prices, reverse):
    """Return 9 times the half-score and 9 times the central odd rate."""
    w0, w1 = wing
    l0, l1, l2 = prices
    if reverse:
        w0, w1, l0, l2 = w1, w0, l2, l0
    total = 6 * core + 2 * w0 + 4 * w1 + 16 * l0 + 6 * l1 + 8 * l2
    middle = 6 * core - 4 * w0 - 2 * w1 + 4 * l0 + 9 * l1 - 4 * l2
    return total, middle


def trial(prepared, word):
    psi = n.ID[n.WORDS.index(tuple(map(int, word)))]
    pairs = []
    for wing, core, end in [(2, 3, 0), (5, 4, 4)]:
        rates = []

        def read(j, sweep):
            cut, gain, raw, _ = prepared[j]
            stop = 2 * sweep + cut % 2
            if j == core and cut % 2 == 0:
                stop += 2
            assert stop >= cut
            v = prefix(stop - cut) @ psi
            p = (v.conj() @ raw @ v).real
            rates.append(p.tolist())
            return gain @ np.r_[1, p]

        visits = [read(wing, m) for m in (1, 2)]
        central = read(core, 1)
        prices = []
        for m in (1, 3, 5):
            u = prefix(m) @ psi
            prices.append(float((u.conj() @ n.P[end] @ u).real))
        a, b = side(visits, central, prices, prepared[core][0] % 2 == 0)
        pairs.append(
            dict(
                raw_home=rates,
                ends=prices,
                half=float(a / 9),
                predicted_34=float(b / 9),
            )
        )
    v = prefix(3) @ psi
    return dict(
        word=word,
        sides=pairs,
        Q=sum(p["half"] for p in pairs),
        held_34=float((v.conj() @ n.P[2] @ v).real),
    )


def receipt():
    panels = {}
    for entry, sheet in pg.registration().items():
        prepared = {j: calibrate(sheet, j) for j in range(2, 6)}
        panels[entry] = dict(
            visitors=[sheet[1][j, 0][0] for j in prepared],
            cuts=[v[0] for v in prepared.values()],
            calibration=[
                dict(weights=w.tolist(), pilots=p.tolist())
                for _, w, _, p in prepared.values()
            ],
            trials=[trial(prepared, word) for word in WORDS],
        )
    return {
        "guides": panels,
        "scope": "Simulated home rates at second spoke contact. Whole neutral sweeps as unprobed prefixes. Both ends read on fresh copies.",
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
