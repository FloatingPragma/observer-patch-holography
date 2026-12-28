"""Cross paid target preparations and one probe in a fixed calibrated cell."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE.parent / "recurring_charge/acquire.py"))
price = runpy.run_path(str(HERE.parent / "pair_line/acquire.py"))["prices"]
sphere = lab["sphere"]
U = 32676884
F, W, P = sphere.chart(U)
PARK = (
    32670721,
    32670723,
    32670725,
    32674305,
    32674309,
    32674313,
    32674315,
    32674317,
    32674321,
    32674323,
)


def take(bare, ids, reporters, mode, k, j, *, retain=False):
    stock = np.zeros_like(bare.a.stock)
    hand = np.zeros_like(bare.a.hand)
    mask = np.zeros_like(bare.a.mask)
    for u, tag in ((F, 1), (P, 2)):
        stock[ids[u]] = 1
        hand[ids[u]] = sphere.chart(u).index(U)
        mask[ids[u]] = 0 if mode == "plain" else tag
    if mode == "preturned":
        hand[ids[U]] = k
    cold = sphere.Settlement(
        replace(bare.a, stock=stock, hand=hand, mask=mask)
    ).advance()
    assert cold.settled and not lab["counts"](cold).any()

    def give(parent, admissions):
        homes = [ids[u] for u in admissions]
        bank = sphere.reserve(parent, homes)
        sphere.advance_reserved(bank, homes, limit=0)
        return bank

    def issued(bank, stations):
        before = lab["counts"](bank)
        if stations:
            assert lab["mounted"](bank, [ids[u] for u in stations]) == 0
        return lab["delta"](bank, before)

    use_source = mode in ("live", "preturned", "plain")
    admission = list(PARK[:7])
    if use_source:
        admission = [F] * 7
    elif mode == "direct":
        admission = [U] * 3 + list(PARK[:4])
    bank = give(cold, admission)
    capture = issued(bank, [F] * 7 if use_source else [])
    dose = 0 if mode == "preturned" else k
    preparation = [U] * dose + list(PARK[7 : 9 - dose])
    bank = give(bank, preparation)
    turns = issued(bank, [U] * j)
    assay = lab["inventory"](bank, ids, reporters)
    work = price(bank, ids, [U])[str(U)]
    prefix = dict(
        admission=admission,
        capture=capture,
        preparation=preparation,
        turns=turns,
        assay=assay,
        work=work,
    )
    if retain:
        return bank, prefix
    shots = []
    for probe in (False, True):
        grant = P if probe else PARK[9]
        cp = give(bank, [grant])
        incident = issued(cp, [P] if probe else [])
        before = lab["counts"](cp)
        successes = 0
        while (status := int(lab["mounted"](cp, [ids[U]]))) == 0:
            successes += 1
        assert status == 8
        shots.append(
            dict(
                grant=grant,
                incident=incident,
                out=lab["delta"](cp, before),
                paid=successes,
                stop=status,
            )
        )
    return dict(**prefix, shots=shots)


def run(width):
    with gzip.open(HERE.parent / "recurring_charge/books.json.gz") as stream:
        reporters = json.load(stream)["reporters"]
    cases = {}
    for priority in (0, 1):
        bare, ids, roster = lab["apparatus"](width, priority, False, reporters)
        for actor in (U, F, P):
            assert all(
                bare.near[ids[actor], i] == ids[v]
                for i, v in enumerate(sphere.chart(actor))
            )
            assert str(actor) in roster
        for k in range(3):
            for mode, js in (
                ("live", range(3)),
                ("plain", [k]),
                ("direct", [k]),
                ("empty", [0]),
                ("preturned", [0]),
            ):
                for j in js:
                    cases[f"{priority}/{mode}/{k}/{j}"] = take(
                        bare, ids, reporters, mode, k, j
                    )
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the missing archive.")
    data = run(5)
    assert data == run(9)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "42 target preparations and 84 real probes/controls agree on physical collars 5 and 9."
    )
