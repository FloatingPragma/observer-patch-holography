"""Two closed work currents, their independently funded buyers, and a matched capture."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
BENCH, S, SERVICE = (OLD[k] for k in ("BENCH", "S", "SERVICE"))


def measure(width):
    def load(path):
        with gzip.open(path) as f:
            return json.load(f)

    old = load(HERE.parent / "level202.json.gz")
    static = load(BENCH["STATIC"] / "books.json.gz")
    mesh, ids, _ = BENCH["API"]["LAB"]["apparatus"](width)
    names = old["names"].copy()
    inv = {v: u for u, v in ids.items()}
    for i in (1, 3, 8):
        for v in mesh.near[ids[names[i]]]:
            u = inv[int(v)]
            if u not in names:
                names.append(u)
    loc = [ids[u] for u in names]
    index = {v: i for i, v in enumerate(loc)}
    chart = [
        [
            [index.get(int(v)) for v in mesh.near[u]],
            [index.get(int(v)) for v in mesh.priority[u] if v >= 0],
        ]
        for u in loc
    ]
    stock = np.zeros_like(mesh.stock)
    stock[[ids[u] for u in static["sites"]]] = 1
    hand = np.zeros_like(mesh.hand)
    hand[loc[:12]] = static["initial"]
    mesh = replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    motor = loc[12]

    def delta(b, prior):
        return [
            [index[int(u)], b.words(u)[prior[u] :].tobytes().hex()]
            for u in np.flatnonzero(b.credit + b.debit - prior)
        ]

    def pay(b, i):
        return SERVICE["mounted"](b, [loc[i]])

    def assay(b, i):
        a = S.reserve(b, {loc[i]: 1})
        stub = a.credit + a.debit
        status = pay(a, i)
        assert status in (0, 8)
        if status == 8:
            assert not delta(a, stub)
            S.advance_reserved(a, {loc[i]: 1}, limit=0)
            assert pay(a, i) == 0
        return [status, delta(a, stub)]

    def ask(b):
        a = S.reserve(b, {loc[2]: 1})
        S.advance_reserved(a, {loc[2]: 1}, limit=0)
        prior = a.credit + a.debit
        assert pay(a, 2) == 0
        return {"question": delta(a, prior), "prices": [assay(a, i) for i in (1, 3, 8)]}

    def probes(b):
        rows = []
        for i in range(6):
            a = S.reserve(b, {loc[i]: 1})
            S.advance_reserved(a, {loc[i]: 1}, limit=0)
            prior = a.credit + a.debit
            while ready := (np.flatnonzero(a.stock[loc[:6]] > 1)).tolist():
                assert len(ready) == 1 and pay(a, ready[0]) == 0
            rows.append(delta(a, prior))
        return rows

    cases = {}
    for opening in range(3):
        for i in range(6):
            hand[loc[i]] = (chart[i][0].index((i - 1) % 6) + opening) % 3
        cold = S.Settlement(replace(mesh, hand=hand.copy())).advance()
        b = S.reserve(cold, {motor: 48, loc[0]: 1})
        S.advance_reserved(b, {motor: 48}, limit=0)
        while not b.credit[loc[6]]:
            assert pay(b, 12) == 0
        start = b.credit + b.debit
        cuts = {}
        for step in range(14):
            if step == 6 * opening:
                S.advance_reserved(b, {loc[0]: 1}, limit=0)
            if step in (0, 6, 12, 13) and step >= 6 * opening:
                cuts[step] = dict(
                    science_and_clock=delta(b, start),
                    bids=[assay(b, i) for i in (2, 3)],
                    blank=[assay(b, i) for i in (1, 3, 8)],
                    probe=ask(b),
                )
            if step < 13:
                if step >= 6 * opening:
                    (j,) = np.flatnonzero(b.stock[loc[:6]] > 1)
                    assert pay(b, int(j)) == 0
                assert SERVICE["mounted"](b, [motor] * 3) == 0
        remaining = 48 - int(b.debit[motor])
        assert SERVICE["mounted"](b, [motor] * remaining) == 0
        assert not b.remaining
        words = delta(b, np.zeros_like(b.credit))
        cases[opening] = dict(cuts=cuts, closing=words, probes=probes(b))
    ensemble = run_path(str(HERE / "ensemble.py"))["acquire"](
        mesh, hand, loc, chart, S, SERVICE, assay, delta, pay
    )
    return dict(names=names, chart=chart, cases=cases, ensemble=ensemble)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = measure(4)
    assert data == measure(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Three matched science captures, two collars, with held and closing queries.")
