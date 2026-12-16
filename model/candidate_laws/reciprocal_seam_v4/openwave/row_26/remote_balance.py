"""Two first differences for the balanced family and a matched circulation control."""

from fractions import Fraction as F
import json
from pathlib import Path

from . import balanced_signal as bs

OUT = Path(__file__).with_suffix(".json")
# Additional signed turns in exactly the dart order of balanced_signal.TURNS.
# fmt: off
EXTRA = (
     2, -1,  1,  4,  0, -1, -1,  2, -1,  2,
     3,  1,  1,  1,  2,  1,  0,  1,  2,  0,
     0,  0, -4,  1, -3,  0, -1,  4,  0, -1,
     0,  2, -1, -1,  0,  0, -3, -1, -4,  0,
    -3,  3,  0,  0, -1,  0,  0,  0,  5, -1,
)
# fmt: on


def infer(dp, dq):
    a, b = round(9 * dp) + 13, round(9 * dq) - 31
    code = 4 * b - 5 * a
    d = int(code % 149 != 0)
    t, i = divmod(code + 12 * d, 149)
    u, j = divmod(21 * a + 13 * b - 110 * d, 149)
    if i or j:
        raise ValueError("outside the calibrated lattice")
    return d, t, u, t + 2 * (1 - d), u + F(4, 27) * (1 - d)


def replay(t, u, active, extra=False):
    p, labels, e, pairs, bk = bs.prepare(t, u)
    graph = p.chart
    if extra:
        for n, (i, j, *_) in zip(EXTRA, bs.TURNS, strict=True):
            face = graph.index[bs.pw.iw.wave.link(i, j)]
            for edge in graph.boundary[face]:
                bs.fr.outside.add(e, edge, n)
    bs.fr.check_charges(e, labels)
    home = p.faces["homes"]
    ports = {tag: tuple(p.reg["panels"][tag]["tap"]) for tag in "PQ"}
    ports.update(
        {s: tuple(home[c] for c in s) for s in (*bs.pw.PAIRS, "BK", "AB", "BC")}
    )
    # For three writes include every face within two crossings of each incident face.
    cells = {graph.face(*d) for edge in ports.values() for d in (edge, edge[::-1])}
    for _ in range(2):
        cells |= {graph.face(b, a) for f in cells for a, b in graph.boundary[f]}
    z = [F()] * len(graph.area)
    initial = labels.copy()
    if active:
        costs, jumps = bs.launch(p, labels, e, z, pairs)
        assert costs == ["0"] * 3 and list(jumps.values()) == [4, -4, 4]
    history = {s: [e[d]] for s, d in ports.items()}
    for _ in range(3):
        e, z = bs.fr.balance.step(graph, (e, z))
        for s, d in ports.items():
            history[s].append(e[d])
        assert e[bk] == e[ports["AB"]] - e[ports["BC"]] + 1
    if active:
        costs, jumps = bs.launch(p, labels, e, z, pairs)
        assert costs == ["0"] * 3 and list(jumps.values()) == [-4, 4, -4]
    assert labels == initial
    price = bs.price_change(graph, bk, e, z, -1)
    return history, price


def report():
    source = json.loads(bs.OUT.read_text())
    rows = []
    for trial in source["trials"]:
        for d, tag in enumerate(("parked", "active")):
            r, cost = replay(trial["t"], trial["u"], d)
            dp, dq = (r[k][1] - r[k][0] for k in "PQ")
            active, t, u, end, last = infer(dp, dq)
            assert (active, t, u) == (d, trial["t"], trial["u"])
            assert list(map(str, r["BK"])) == trial[tag]["BK"]
            assert (end, last) == (r["BK"][3], r["BK"][3] - r["BK"][2])
            assert cost == F(1 - 2 * end + last, 108) == F(trial[tag]["field_if_moved"])
            rows.append(
                [int(9 * dp), int(9 * dq), active, t, u, end, str(last), str(cost)]
            )
    base, price = replay(0, 0, True)
    alt, other = replay(0, 0, True, True)
    assert all(base[k] == alt[k] for k in ("P", "Q", *bs.pw.PAIRS, "BC"))
    assert other - price == F(1, 81 * 108)
    return {
        "manifest": source["manifest"],
        "columns": "9dP 9dQ active t u end_BK last_increment field_if_moved",
        "rows": rows,
        "control": [
            {**{s: list(map(str, v)) for s, v in r.items()}, "field_if_moved": str(x)}
            for r, x in ((base, price), (alt, other))
        ],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
