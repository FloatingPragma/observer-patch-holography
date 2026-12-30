"""Pay one blind probe at the first common relay after either output clears."""

from dataclasses import replace
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = next(
    (
        p
        for p in HERE.parents
        if (p / "experiments/particle_identification/families").is_dir()
    ),
    None,
)
if ROOT is None:
    workspace = next(
        p for p in HERE.parents if (p / "reverse-engineering-reality").is_dir()
    )
    ROOT = (
        workspace
        / "reverse-engineering-reality/model/candidate_laws/level_indexed_repair"
    )
BASE = (
    ROOT
    / "experiments/particle_identification/families/production/two_photons/common_vertex/shared_analyzer"
)
G = run_path(str(BASE / "acquire.py"))
R = run_path(str(BASE / "read.py"))
S = G["S"]


def run(width):
    a, idx, _ = G["LAB"]["LAB"]["apparatus"](width)
    panel = G["load"](BASE / "releases.json.gz")
    original = G["load"](G["SOURCE"]["PAIR"] / "books.json.gz")
    sites = original["sites"]
    ring, rim = sites[:6], sites[6:12]
    paths = panel["paths"]
    signs = R["VERTEX"]["signed"]["effective_meter"](sites[:12])[6:]
    A, B = G["A"], G["B"]
    names = {v: k for k, v in idx.items()}
    stock = np.zeros_like(a.stock)
    hand = np.zeros_like(a.hand)
    stock[[idx[h] for h in ring]] = 1
    for i, h in enumerate(rim):
        for v in sites[12 + 2 * i : 14 + 2 * i]:
            hand[idx[v]] = S.chart(v).index(h)
    for path in paths:
        for u, v in zip(path, path[1:]):
            hand[idx[u]] = S.chart(u).index(v)
            if u not in rim:
                stock[idx[u]] = 1
    hand[idx[A]] = S.chart(A).index(B)
    hand[idx[B]] = S.chart(B).index(A)

    def fund(bank, homes, held=False):
        grants = [idx[u] for u in homes]
        child = S.reserve(bank, grants)
        if held:
            S.advance_reserved(child, grants, limit=0)
            assert G["LAB"]["challenge"].__globals__["mounted"](child, grants) == 0
        else:
            S.advance_reserved(child, grants)
            assert child.settled and not child.stock[a.sink]
        return child

    def delta(bank, base):
        before = base.credit + base.debit
        changed = np.flatnonzero(bank.credit + bank.debit - before)
        return {
            str(names[i]): bank.words(i)[before[i] :].tobytes().hex() for i in changed
        }

    rows = {}
    seen = {}
    hands = list(product(range(3), repeat=6))
    for key, case in panel["cases"].items():
        ls, rs = case["ends"]
        if {signs[ls], signs[rs]} != {-1, 1}:
            continue
        h = next(u for u in paths[ls] if u in paths[rs])
        arms = [paths[z][: paths[z].index(h)] for z in (ls, rs)]
        diff = set(arms[0] + arms[1])
        opening, axis = map(int, key.split("/"))
        report = {}
        for source in ("pair", "fresh"):
            op = hand.copy()
            op[[idx[u] for u in ring]] = hands[opening]
            st = stock.copy()
            if source == "pair":
                st[[idx[ring[axis]], idx[ring[axis + 3]]]] += 1
            start = S.Settlement(
                replace(a, hand=op, stock=st, mask=np.zeros_like(a.mask))
            ).advance()
            for drive, gates in {"in": [B, B], "out": [A, A], "zero": [A, B]}.items():
                driven = fund(start, gates)
                held = []
                for side, slot in enumerate((ls, rs)):
                    landed = fund(driven, [rim[slot]] * (1 if source == "pair" else 2))
                    assert (
                        delta(landed, driven)
                        == case["responses"][drive]["shots"][side]["release"]
                    )
                    held.append(landed)
                    single = fund(landed, [h], held=True)
                    ready = [names[j] for j in np.flatnonzero(single.stock[:-1] >= 2)]
                    assert len(ready) <= 1
                    free = fund(landed, [h])
                    for station in np.flatnonzero(free.credit + free.debit):
                        u = names[station]
                        seen[str(u)] = [
                            list(S.chart(u)),
                            [names[i] for i in a.priority[station] if i >= 0],
                        ]
                    report[f"{source}/{drive}/{slot}"] = [
                        delta(single, landed),
                        delta(free, landed),
                        ready,
                    ]
                if source == "pair":
                    left, right = held
                    assert np.array_equal(left.stock, right.stock)
                    assert left.progress[0] % 2 == right.progress[0] % 2
                    assert left.progress[1] == right.progress[1] == 2
                    assert not np.any(left.mask) and not np.any(right.mask)
                    assert {
                        names[i] for i in np.flatnonzero(left.hand != right.hand)
                    } == diff
        rows[key] = report
    return {"chart": seen, "cases": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record writes initial receipts.")
    result = run(8)
    assert result == run(10)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "returns.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print(len(result["cases"]), "opposite-work meetings replayed at both widths.")
