"""Unrestricted single source admissions, with a supplied marker on diagnostic copies."""

from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parent / "acquire.py"))
TAG = 16
PLAN = "6fb4d5ad2d5b757434ef9ede3650e749e4bf1407816df04fd2112d4572300626"


def instrument(rig, roster, collector):
    from continuation import reserve, advance_reserved

    mesh, loc = rig["mesh"], rig["loc"]

    def run(b, source, dose, marks):
        i = loc(source)
        funds = [i] * dose
        child = reserve(b, funds)
        assert b.settled
        for h, bit in marks.items():
            assert not (child.mask[loc(h)] & bit)
            child.mask[loc(h)] |= bit
        advance_reserved(child, funds)
        assert child.settled
        words = {}
        for h in np.flatnonzero(child.debit + child.credit != b.debit + b.credit):
            u = 2 * mesh.names[h // 2] + int(h % 2)
            if str(u) not in roster:
                roster[str(u)] = RIG["RIG"]["roster"](mesh, u)
            tape = child.words(h)[int(b.debit[h] + b.credit[h]) :].tobytes()
            for w in tape:
                j = w % 8
                if j < 3 and mesh.near[h, j] == mesh.sink:
                    v = roster[str(u)]["doors"][j]
                    assert not RIG["RIG"]["working"](202, v // 2), (u, v)
                    collector.add(v)
            words[str(u)] = tape.hex()
        return child, dict(
            words=words, loss=int(child.stock[mesh.sink]) - int(b.stock[mesh.sink])
        )

    return run


def take(width, archived, programme=None):
    rig = RIG["prepare"](width)
    from continuation import reserve, advance_reserved

    loc, outer = rig["loc"], rig["groups"][-1]
    targets = [
        next(v for v in outer if str(v).endswith(s)) for s in ("788144", "788032")
    ]
    homes = rig["homes"]
    collector = set()
    roster = {}
    rows = {}
    seals = {}

    detector = instrument(rig, roster, collector)

    def shot(b, source, dose, mark):
        _, result = detector(b, source, dose, {source: TAG} if mark else {})
        return result

    for arm in ("0", "01", "02", "blank"):
        b, prep = rig["source_bank"](rig["sources"][arm])
        assert prep == archived["cases"][arm]["preparation"]
        rows[arm] = []
        marks = set(range(6)) if programme is None else set(programme["marks"])
        for stage in range(max(marks) + 1):
            if stage in marks:
                shots = {
                    str(home): [shot(b, home, 1, mark) for mark in (False, True)]
                    for home in homes
                }
                assert shot(b, homes[0], 0, True) == {"words": {}, "loss": 0}
                rows[arm].append(
                    dict(
                        shots=shots,
                        starts={u: int(b.credit[loc(u)]) for u in set(homes + targets)},
                    )
                )
            if programme is None and stage == 0 and arm == "blank":
                for u in targets:
                    candidates = RIG["RIG"]["chart"](u)
                    src = min(
                        v for v in candidates if RIG["RIG"]["working"](202, v // 2)
                    )
                    seals[str(u)] = dict(source=src, row=shot(b, src, 4, True))
            if stage < max(marks):
                old = b
                ids = (
                    [loc(u) for u in outer]
                    if programme is None
                    else [loc(programme["caller"])]
                )
                b = reserve(old, ids)
                for ix in ids:
                    advance_reserved(b, [ix])
                    assert b.settled
                changes = rig["words"](old, b)
                if programme is None:
                    assert changes == archived["cases"][arm]["exterior"][str(stage + 1)]
                else:
                    outer_books = {
                        str(u): changes[str(u)] for u in outer if str(u) in changes
                    }
                    assert outer_books == programme["archive"][arm][0]["pulses"][stage]
    return dict(
        targets=targets,
        homes=homes,
        rows=rows,
        seals=seals,
        roster=roster,
        collector=sorted(collector),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    arch = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    data = take(14, arch)
    assert data == take(18, arch)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(
        "Across collars 14 and 18: 288 fresh one-grant clearings, 48 no-grant checks, four local positive controls."
    )
