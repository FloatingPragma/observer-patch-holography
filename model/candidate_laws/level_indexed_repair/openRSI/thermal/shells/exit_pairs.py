"""Eight equal-radius comparisons without any rim prices. See EXIT_WORK.md."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
X = run_path(str(HERE / "exit_work.py"))
A = X["A"]
DIGEST = "4eef1fa6e73f32a4d4f21488d39db44388e6cce151bd15723458bf1c42aef9a0"
# Two labs, limiting difference in thousandths, observed excess for 256 releases.
PAIRS = (
    (128, 304, 1489, 382),
    (132, 204, 4624, 988),
    (212, 568, 3462, 747),
    (161, 499, -1299, -363),
    (167, 495, 1624, 429),
    (204, 426, 2359, 211),
    (208, 302, 848, 303),
    (267, 365, 2183, 175),
    (2784, 1350, 6983, 1854),
)


def rank(disk, links, xy):
    # Relabel by the three projections onto the central contact directions.
    def label(u):
        x, y = xy[u]
        return tuple(sorted((2 * x, -x + 3 * y, -x - 3 * y)))

    cols = sorted({label(u) for u in disk})
    assert len(cols) == 77

    def row(weights):
        return tuple(weights.get(k, 0) for k in cols)

    inside = set()
    for u in disk:
        if set(links[u]) <= disk:
            eq = Counter({label(u): 3})
            eq.subtract(label(v) for v in links[u])
            inside.add(row(eq))
    assert len(inside) == X["independent"](sorted(inside)) == 68
    rows = sorted(inside)
    for u, v, _, _ in PAIRS[:8]:
        assert X["G"]["norm"](xy[u]) == X["G"]["norm"](xy[v]) and label(u) != label(v)
        rows.append(row({label(u): 1, label(v): -1}))
    assert X["independent"](rows) == 76


def check():
    assert (
        __debug__
        and sha256((HERE / "PAIR_PLAN.md").read_bytes()).hexdigest() == A["PAIR_PLAN"]
    )
    raw = decompress(A["PAIR_PATH"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    _, links, hand, _, loads, _, stored = A["A"]["load"]()
    disk = A["LAB"]["regions"](links)[0][0]
    xy, _ = X["G"]["chart"](links, 1338, 22)
    rank(disk, links, xy)
    value = X["radial"](disk, links, xy, 1338)
    lim = X["prices"](disk, links, value)
    earlier = decompress(A["PATH"].read_bytes())
    assert sha256(earlier).hexdigest() == X["DIGEST"]
    for (rev, trials), (key, rows), (prev, first) in zip(
        stored, json.loads(raw), json.loads(earlier), strict=True
    ):
        assert rev == prev
        assert key == rev and tuple(r[0] for r in rows) == A["MORE"]
        doors, empty = A["LAB"]["start"](links, hand, loads, trials, "low", False)
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        [central] = [series[0] for u, _, series in first if u == 1350]
        n, _ = X["trial"](1350, central, disk, links, slots, doors, value)
        counts = {1350: n}
        for u, serial, (records,) in rows:
            assert not serial
            counts[u], _ = X["trial"](u, records, disk, links, slots, doors, value)
        for u, v, milli, observed in PAIRS:
            assert counts[u] - counts[v] == observed
            assert value[u] == value[v]
            for i in (0, 1):
                assert abs(1000 * (lim[u][i] - lim[v][1 - i]) - milli) < Fraction(1, 2)
        print(
            rev,
            "Eight radius comparisons and 2784 against 1350",
            counts[2784] - counts[1350],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
