"""Illuminate the complete cut enclosing the two weighed jobs."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
OVERLAP = HERE.parent
relay = run_path(str(OVERLAP / "deliver.py"))
base = relay["base"]
rig = relay["RIG"]


def capture(width):
    from continuation import advance_reserved, reserve

    mesh, _, _ = rig["opening"](0, 1, width)
    with gzip.open(OVERLAP / "books.json.gz", "rt") as stream:
        reference = json.load(stream)[str(width)]
    path = relay["route"](*reference["hubs"])
    interior = set(path) | {v for h in path for v in rig["chart"](h)}
    gates = sorted(
        (h, v) for h in interior for v in rig["chart"](h) if v not in interior
    )
    exterior = sorted({v for _, v in gates})
    assert set(sum(reference["groups"], [])) <= interior
    assert all(
        h // 2 in mesh.names and rig["working"](202, h // 2)
        for h in interior | set(exterior)
    )
    cases = {}
    working = []

    def shoot(bits, before, after, groups, hubs, loc, words):
        key = "".join(map(str, bits))
        if key in cases:
            return
        if not working:
            working.append(after)
        original = working[0]
        for field in ("stock", "hand", "mask"):
            assert np.array_equal(getattr(after, field), getattr(original, field))
        # Starting lane matters as soon as fresh work is admitted.
        assert after.settled and int(after.progress[0] % 2) == int(
            original.progress[0] % 2
        )
        source = reference["cases"][key]
        assert source["probe"] == words(after, before)
        prefix = {
            str(h): after.words(loc(h)).tobytes().hex()
            for home in mesh.names
            for h in (2 * home, 2 * home + 1)
            if len(after.words(loc(h)))
        }
        assert prefix == {
            h: source["pre"].get(h, "") + source["probe"].get(h, "")
            for h in source["pre"].keys() | source["probe"].keys()
        }
        shots = {}
        for payer in exterior:
            for dose in (1, 4):
                funds = [loc(payer)] * dose
                bank = reserve(after, funds)
                advance_reserved(bank, funds, limit=0)
                assert (
                    not words(bank, after)
                    and bank.stock[loc(payer)] == after.stock[loc(payer)] + dose
                )
                advance_reserved(bank)
                fresh = words(bank, after)
                plain = reserve(after, funds)
                advance_reserved(plain, funds)
                assert plain.settled and bank.settled and words(plain, after) == fresh
                assert (bank.stock == plain.stock).all() and (
                    bank.hand == plain.hand
                ).all()
                shots[f"{payer}/{dose}"] = {
                    "fresh": fresh,
                    "loss": int(bank.stock[-1] - after.stock[-1]),
                }
        cases[key] = dict(prefix=prefix, shots=shots)

    result = base["run"](width, shoot)
    return dict(
        path=path,
        interior=sorted(interior),
        gates=gates,
        cases=cases,
        rosters=result["rosters"],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = json.dumps(
        {str(w): capture(w) for w in (1, 2)}, sort_keys=True, separators=(",", ":")
    ).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as stream:
            stream.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(target.read_bytes()) == data
    print(
        "Replayed both collars, four original paired sources, both doses, parked and ordinary release."
    )
