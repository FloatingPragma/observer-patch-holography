"""Read the bilateral books and check the conditional two-copy witness with exact arithmetic."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json


HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parents[4] / "experiments/particle_identification"
EXCHANGE = EXPERIMENTS / "photon/exchange"
WORDS = (42, 2, 15, 0)
BITS = ("11", "12", "21", "22")
HALF = F(1, 2)


def books(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def read_book():
    raw = books(HERE / "books.json.gz")
    doors = {int(s): xs for s, xs in raw["doors"].items()}
    decode = run_path(str(EXCHANGE / "read.py"))["decode"]
    hits, dates, bare = {}, {}, {}
    for key, shot in raw["shots"].items():
        device, word, bits = key.split("/")
        x, y = map(int, bits)
        local, absorbed, _ = decode(shot, doors, 653)
        first = local[1676][:2]
        assert [(r[0], r[1], r[2], r[3]) for r in first] == [
            (True, 1679, x, 1),
            (True, 1689, y, 2),
        ]
        issue = local[1676][2]
        assert not issue[0] and issue[2:4] == (x | y, 2)
        assert len(absorbed) == 2 and {d["gate"] for d in absorbed} <= {1301, 1311}
        target = local[1301]
        markers = [
            i
            for i in range(1, len(target))
            if all(e[:2] == (True, 1394) for e in target[i - 1 : i + 1])
        ]
        assert markers == [len(target) - 1]
        paid = [e for e in target[:-2] if e[:2] == (False, 1306)]
        assert all(e[2] == x | y for e in paid)
        assert len(paid) == sum(d["gate"] == 1301 for d in absorbed)
        # Enroll every trial. The closing receipts give a dated negative even for no exit.
        hits[device, word, bits] = int(len(paid) == 1 and paid[0][2] == 3)
        dates[device, int(word)] = tuple(e[3] for e in target[-2:])
        key = device, int(word)
        bare_tape = {u: bytes(b % 8 for b in bytes.fromhex(t)) for u, t in shot.items()}
        assert bare.setdefault(key, bare_tape) == bare_tape
    assert len(hits) == 32
    assert dates == {
        (device, w): (end - 1, end)
        for device, ends in [("primary", (6, 4, 4, 5)), ("held", (6, 5, 4, 5))]
        for w, end in zip(WORDS, ends, strict=True)
    }
    panels = {
        d: {
            bits: F(sum(hits[d, str(w), bits] for w in WORDS), len(WORDS))
            for bits in BITS
        }
        for d in ("primary", "held")
    }
    assert list(panels["primary"].values()) == [0, HALF, HALF, 0]
    assert list(panels["held"].values()) == [0, F(3, 4), F(3, 4), 0]
    assert sum(panels["primary"].values()) / 4 == F(1, 4)
    # Use complete, equally weighted opening panels in each arm. Only the pairing of inputs changes.
    same, crossed = ("11", "22"), ("12", "21")
    assert [
        sum(panels["primary"][b] for b in group) / 2 for group in (same, crossed, same)
    ] == [0, HALF, 0]
    # Every bit pair occurs once, but here the chosen *opening* reveals whether the bits agree.
    manip = [("11", 15), ("12", 42), ("21", 2), ("22", 0)]
    assert sorted(w for _, w in manip) == sorted(WORDS)
    assert [b for b, _ in manip] == list(BITS)
    assert sum(hits["primary", str(w), b] for b, w in manip) == 0
    return panels


def matrices():
    # Gaussian fractions as ordered pairs (real, imaginary).
    def density(p, off):
        a, b = off
        return [[(p, 0), (a, b)], [(a, -b), (1 - p, 0)]]

    def times(x, y):
        a, b = x
        c, d = y
        return (a * c - b * d, a * d + b * c)

    def conjugate(x):
        return x[0], -x[1]

    def probability(a, b, z):
        two = list(product(range(2), repeat=2))
        value = [F(0), F(0)]
        for i, j in two:
            for k, m in two:
                if i == j or k == m:
                    continue
                # The only supported coordinates are 01 and 10.
                e = (HALF, 0) if i == k else z if i == 0 else conjugate(z)
                part = times(e, times(a[k][i], b[m][j]))
                for n, v in enumerate(part):
                    value[n] += v
        assert value[1] == 0 and 0 <= value[0] <= 1
        return value[0]

    for p in (F(1, 2), F(1, 3)):
        variance = p * (1 - p)
        for c in ((F(0), F(0)), (F(1, 5), F(1, 5)), (p, F(0))):
            norm = sum(x * x for x in c)
            assert norm <= variance
            rho = density(p, c)
            for z in ((F(0), F(0)), (-HALF, F(0)), (F(-3, 10), F(2, 5)), (F(0), HALF)):
                assert sum(x * x for x in z) <= HALF**2
                q0 = probability(rho, rho, z)
                assert q0 == variance + 2 * z[0] * norm
                assert norm >= variance - q0
                if q0 < variance:
                    assert (z[0] + HALF) ** 2 + z[1] ** 2 <= q0 / (2 * variance)
                for phase in ((-1, 0), (0, 1), (F(3, 5), F(4, 5))):
                    for n, rotation in ((1, phase), (2, times(phase, phase))):
                        acted = density(p, times(c, rotation))
                        average = (
                            probability(rho, acted, z) + probability(acted, rho, z)
                        ) / 2
                        assert average == variance + (q0 - variance) * rotation[0]
                        if n == 1:
                            q1 = average
                        elif q1 != q0:
                            assert (average - q0) / (q1 - q0) == 2 * (1 + phase[0])
    # Diagonal false meter, antisymmetric meter, and every convex admixture pass the same basis tests.
    b0, b1 = (density(p, (0, 0)) for p in (1, 0))
    plus = density(HALF, (HALF, 0))
    for t in (F(0), F(1, 5), F(1)):
        z = (-t / 2, F(0))
        assert [probability(a, b, z) for a, b in product((b0, b1), repeat=2)] == [
            0,
            HALF,
            HALF,
            0,
        ]
        assert probability(plus, plus, z) == (1 - t) / 4


def controls():
    # Hidden classical internal mode: every calibration uses h=0; science on h=1 always gives zero.
    def effect(x, h, y, k):
        return HALF * (x != y) * (h == k == 0)

    assert [effect(x, 0, y, 0) for x, y in product(range(2), repeat=2)] == [
        0,
        HALF,
        HALF,
        0,
    ]
    assert sum(effect(x, 1, y, 1) for x, y in product(range(2), repeat=2)) == 0
    # An independently qualified antisymmetric effect covers internal multiplicity too.
    # Mix two pure states on disjoint internal flags with equal weight; both orders have population 1/2.
    for c1, c2 in product((F(0), F(1, 4), -F(1, 4)), repeat=2):
        # Within each of the two flag sectors, rho has diagonal (1/4,1/4) and off-diagonal cj.
        block_norm = c1 * c1 + c2 * c2
        purity = 4 * F(1, 4) ** 2 + 2 * block_norm
        assert block_norm >= F(1, 4) - (1 - purity) / 2
    # At the finite-error boundary: four percent bad-output contamination and two percent
    # basis calibration error can lower a balanced all-diagonal q to 0.96*(0.25-0.02).
    eps, bad = F(1, 50), F(1, 25)
    assert (1 - bad) * (F(1, 4) - eps) == F(138, 625)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    panels = read_book()
    multiplicity = run_path(str(EXPERIMENTS / "matter/exchange/multiplicity/check.py"))
    for name, held in (("books.json.gz", False), ("held-books.json.gz", True)):
        expected = F(3, 4) if held else HALF
        assert multiplicity["archive"](name, held) == [expected] * 3
    matrices()
    controls()
    for name, panel in panels.items():
        print(f"{name} counts {', '.join(map(str, panel.values()))} on 11,12,21,22.")
    print(
        "Independent fair classical bits 1/4; paired fair bits fake idle/once/twice 0,1/2,0."
    )
    print(
        "Both old raw exchange excesses vanish. Conditional two-copy witness and phase controls pass."
    )
    deck = json.loads((HERE / "replay.json").read_text())
    assert (deck["id"], deck["rows"]) == ("two-copy-phase-control", ["OW-01", "OW-12"])
    assert all((HERE / panel["evidence"]).is_file() for panel in deck["frames"])
    assert [[x["value"] for x in panel["values"]] for panel in deck["frames"]] == [
        ["2", "4"],
        [str(panels["primary"]["12"]), str(panels["held"]["21"])],
        [str(sum(panels["primary"].values()) / 4), "0"],
        ["1/4", "0"],
    ]
