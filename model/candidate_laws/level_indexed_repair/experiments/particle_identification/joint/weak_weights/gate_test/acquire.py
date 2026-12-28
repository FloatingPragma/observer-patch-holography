"""Two registered ordinary service requests after the recurring flight has cleared."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "recurring_charge"
old = runpy.run_path(str(PRIOR / "acquire.py"))
sphere, counts, delta, mounted = (
    old[k] for k in ("sphere", "counts", "delta", "mounted")
)
G = 32676889
SUCCESSORS = (32676876, 32676866)


def take(cold, ids, source, successor, reporters):
    grants = [] if source is None else [ids[source]]
    bank = sphere.reserve(cold, grants)
    sphere.advance_reserved(bank, grants, limit=0)
    frames = []
    while not bank.settled:
        before = counts(bank)
        bank.advance(limit=1)
        if frame := delta(bank, before):
            frames.append(frame)
    assay = old["inventory"](bank, ids, reporters)
    probe = sphere.reserve(bank, [ids[G]])
    sphere.advance_reserved(probe, [ids[G]], limit=0)
    tasks = []
    for v in (G, successor):
        before = counts(probe)
        status = int(mounted(probe, [ids[v]]))
        assert status in (0, 8)
        tasks.append(dict(status=status, books=delta(probe, before)))
    return dict(
        grants=[] if source is None else [source],
        frames=frames,
        assay=assay,
        tasks=tasks,
    )


def run(width):
    with gzip.open(PRIOR / "books.json.gz") as stream:
        previous = json.load(stream)
    reporters = previous["reporters"]
    rosters, cases = [], {}
    for priority in (0, 1):
        bare, ids, roster = old["apparatus"](width, priority, False, reporters)
        rosters.append(roster)
        for successor in SUCCESSORS:
            for v in (G, successor):
                assert all(
                    bare.near[ids[v], j] == ids[w]
                    for j, w in enumerate(sphere.chart(v))
                )
            for door in range(3):
                for resident in (0, 1):
                    stock, hand = bare.a.stock.copy(), bare.a.hand.copy()
                    for v in SUCCESSORS:
                        stock[ids[v]] = int(v != successor or resident)
                    hand[ids[G]] = sphere.chart(G).index(successor)
                    hand[ids[successor]] = door
                    cold = sphere.Settlement(
                        replace(bare.a, stock=stock, hand=hand)
                    ).advance()
                    assert cold.settled and not counts(cold).any()
                    key = f"{priority}/{successor}/{door}/{resident}"
                    cases[key] = {
                        name: take(cold, ids, v, successor, reporters)
                        for name, v in (
                            ("plus", old["PLUS"]),
                            ("zero", old["ZERO"]),
                            ("direct", G),
                            ("blank", None),
                        )
                    }
    return dict(rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    data = run(5)
    assert run(9) == data
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("96 capture and control preparations; widths 5 and 9 agree.")
