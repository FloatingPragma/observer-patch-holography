"""Find four-exposure comparisons that cancel every single-bond response."""

from collections import Counter
from fractions import Fraction
import gzip
from itertools import product
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
GUIDE = HERE.parents[1]


def observed_features(row, panels):
    # Include station identities and absent pages. A distinct function may be
    # assigned to each panel for this mounting.
    grants = Counter(donor for batch in row["funding"] for donor in batch)
    return Counter(
        (panel, tuple((grants[u], row["pages"].get(str(u), "")) for u in panel))
        for panel in panels
    )


def combine(panels, exposures):
    net = Counter()
    for sign, row in exposures:
        measured = observed_features(row, panels)
        if sign == 1:
            net.update(measured)
        else:
            net.subtract(measured)
    return {key: n for key, n in net.items() if n}


def infer(x, y, long_difference, short_difference):
    # With x=u2-u0 and y=u4-u2 return m0-m2 and m2-m4.
    q = x * x + x * y + y * y
    if not q:
        raise ValueError("The projected terminal velocities coincide")
    return (
        Fraction(x * long_difference + y * short_difference, q),
        Fraction(x * short_difference - (x + y) * long_difference, q),
    )


def first_tag(pages, chart, payer, witness):
    """Read the witness's first credit and match its payer's first issue."""
    assert chart[str(payer)][0][0] == witness
    send = next(w for w in bytes.fromhex(pages[str(payer)]) if w % 8 < 3)
    receive = bytes.fromhex(pages[str(witness)])[0]
    assert send % 8 == 0 and receive % 8 == 3 + chart[str(witness)][1].index(payer)
    assert send // 8 == receive // 8
    return receive // 8


def run():
    banks = json.loads(gzip.decompress((GUIDE / "books.json.gz").read_bytes()))
    marked = json.loads(
        gzip.decompress((HERE.parent / "relay-books.json.gz").read_bytes())
    )
    chart = json.loads((GUIDE / "aperture.json").read_bytes())
    sites = {int(u) for u in chart}
    # A station outside the recorded aperture has an empty book. Include it
    # as the other endpoint of an incident physical bond. Edges with two
    # unchanged outside endpoints cancel because the four signs sum to zero.
    bonds = {tuple(sorted((int(u), v))) for u in chart for v in chart[u][0]}
    panels = [(u,) for u in sites] + sorted(bonds)
    terms = {
        "short": ((0, 4), (2, 4), "ij"),
        "long": ((0, 2), (2, 4), "ji"),
    }
    # On the long guide the first pair is compared to order ij, the second ji.
    masses = {0: (1, 5), 2: (2, 7), 4: (4, 8)}
    calibration = {0: -1, 2: 0, 4: 1}
    deflection = {}
    controls = Counter()
    for choices in product(range(2), repeat=3):
        selected = dict(zip((0, 2, 4), choices))
        m = {i: masses[i][choice] for i, choice in selected.items()}
        deltas = {}
        for setting, (left, right, last_schedule) in terms.items():
            data = banks[setting]["cases"]
            exposures = []
            wrong = []
            expected = []
            names = []
            for k, pair in enumerate((left, right)):
                i, j = pair
                key = f"{i},{j}/{selected[i]}{selected[j]}/"
                schedule = "ij" if k == 0 else last_schedule
                serial, joint = data[key + schedule], data[key + "joint"]
                assert joint["pages"]["1841"] == serial["pages"]["1841"]
                # The two post-capture work challenges have identical outputs.
                assert joint["work"] == serial["work"]
                sign = 1 if k == 0 else -1
                exposures.extend([(sign, joint), (-sign, serial)])
                names.extend([(sign, key + "joint"), (-sign, key + schedule)])
                other = data[key + ("ji" if schedule == "ij" else "ij")]
                wrong.extend([(sign, joint), (-sign, other if k == 0 else serial)])
                expected.append((m[i] - m[j]) * (calibration[j] - calibration[i]))
            assert not combine(panels, exposures)
            assert combine([(1841,)], wrong)
            payer, witness = (1960, 2025) if setting == "short" else (1896, 1873)
            first_reads = {}
            for placement, cuts in marked["cases"][setting].items():
                values = [
                    first_tag(cuts[name], chart, payer, witness) for _, name in names
                ]
                first_reads[placement] = sum(
                    sign * (value & 1)
                    for (sign, _), value in zip(names, values, strict=True)
                )
            assert first_reads == {
                "blank": 0,
                "gates": -1,
                "rotated": 0 if setting == "short" else 1,
            }
            controls[setting] += 1
            deltas[setting] = expected[0] - expected[1]
        estimated = infer(1, 1, deltas["long"], deltas["short"])
        assert estimated == (m[0] - m[2], m[2] - m[4])
        deflection[choices] = deltas
    assert controls == {"short": 8, "long": 8}
    assert deflection[0, 0, 0] == {"short": -4, "long": 1}
    # Singular adjacent velocity gaps are allowed, as are reversed directions.
    for x, y in ((0, 2), (3, 0), (-1, 1), (-2, -3)):
        a, b = -5, 4
        assert infer(x, y, a * x - b * y, a * (x + y) + b * x) == (a, b)
    print("16 four-exposure contrasts cancel all station and bond-book responses.")
    print("All 16 wrong-order controls distinguish the preparations at 1841.")
    print("First-credit bit 1 at 2025 and 1873: L,S = (0,0), (-1,-1), (+1,0)")
    print("for blank, original and rotated gate marks. Every ticket carries one unit.")
    print("Supplied mass/velocity standard: long +1, short -4; equal masses: both 0.")


if __name__ == "__main__":
    run()
