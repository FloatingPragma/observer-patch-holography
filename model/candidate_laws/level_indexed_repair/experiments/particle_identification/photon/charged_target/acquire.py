"""Join a released angular pulse to a separately calibrated, signed target."""

from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
SP = runpy.run_path(str(PI / "energy/recoil/sphere.py"))
FIELD = runpy.run_path(str(HERE.parent / "field_release/acquire.py"))
CHARGE = runpy.run_path(str(PI / "charge/read.py"))
BENCH = FIELD["BENCH"]
ATTEMPT = runpy.run_path(str(HERE.parent / "loss/acquire.py"))["attempt"]
T, B, A, SWITCH = 32676884, 32676891, 32676979, 32676988
peers = SP["chart"]
reserve, admit = SP["reserve"], SP["advance_reserved"]


def load(p):
    with gzip.open(p, "rt") as f:
        return json.load(f)


guide = load(HERE / "guide.json.gz")
archive = load(HERE.parent / "field_release/books.json.gz")
charge = load(PI / "charge/books.json.gz")
q, offsets = CHARGE["calibrate"](charge)
fields = sorted(set(archive["faces"][0]) | set(archive["faces"][1]))
reports = sorted(set(charge["sites"]) | set(fields))


@cache
def mesh_at(width):
    stations = set(guide) | set(reports) | set(map(int, archive["rosters"])) | {T}
    for _ in range(width - 1):
        stations.update(v for u in tuple(stations) for v in peers(u))
    mesh = SP["native_map"](stations)
    priority = np.sort(mesh.near, axis=1)
    priority[priority == mesh.sink] = -1
    mesh = replace(mesh, priority=priority, mask=np.zeros_like(mesh.mask))
    ids = {
        2 * h + lane: 2 * i + lane for i, h in enumerate(mesh.names) for lane in (0, 1)
    }
    return mesh, ids


def paid(bank, ids, u):
    i = ids[u]
    # A positive native issue appends one word at the payer and the payee.
    if not ATTEMPT(bank, i):
        return None
    op = int(bank.words(i)[-1])
    assert op < 3
    v = peers(u)[op]
    got = None if SP["drain"](v // 2) else int(bank.words(ids[v])[-1])
    assert got is None or 3 <= got < 6
    return [op, got]


def census(bank, ids, tested):
    child = reserve(bank, {ids[u]: 2 for u in reports})
    admit(child, {ids[u]: 2 for u in reports}, limit=0)
    # Earlier participants can fund one another, but a target's first door
    # remains unchanged until it pays its own single requested issue.
    ballots = [paid(child, ids, u) for u in reports]
    assert all(v is not None for v in ballots)
    prices = {}
    for u in tested:
        child = reserve(bank, [ids[u]])
        tests = []
        while True:
            event = paid(child, ids, u)
            tests.append(event)
            if event is None:
                break
            assert len(tests) <= 2
        admit(child, [ids[u]], limit=0)
        tests.append(paid(child, ids, u))
        assert tests[-1] is not None
        prices[u] = tests
    return {"ballots": ballots, "prices": prices}


def book(bank):
    return {
        int(2 * bank.a.names[i // 2] + int(i % 2)): bank.words(i).tobytes().hex()
        for i in np.flatnonzero(bank.credit + bank.debit)
    }


def setup(width, turn, sign, arm, donor):
    mesh, ids = mesh_at(width)
    s, h = mesh.stock.copy(), mesh.hand.copy()
    _, loc, _, optical_h = BENCH["base"](15, 2, turn)
    for u in map(int, archive["rosters"]):
        h[ids[u]] = optical_h[loc(u)]
    for j, u in enumerate(BENCH["SHUTTERS"]):
        s[ids[u]] = int(j % 3 == 2)
    if arm == "miss":
        s[ids[BENCH["SHUTTERS"][2]]] = 0
    for u, v in zip(guide, guide[1:] + [T]):
        h[ids[u]] = peers(u).index(v)
    if donor is not None:
        h[ids[A]] = peers(A).index(T)
        if donor == A:
            h[ids[SWITCH]] = peers(SWITCH).index(A)
    # Reporters' charging standard fixes the orientation relative to the
    # physical first door, at exactly one resident in all three preparations.
    h[ids[T]] = next(k for k in range(3) if (q[T] + offsets[T][k]) % 3 == sign % 3)
    return replace(mesh, stock=s, hand=h), ids


def acquire(width, donor=None):
    result = {}
    tested = (T, B) if donor is None else (T, A, B)
    rail = guide[: guide.index(SWITCH) + 1] + [A] if donor == A else guide
    launch = B if donor is None else donor
    for turn in (1, -1):
        optical = archive["runs"][f"{turn}/flight"][0]["history"]
        hops = sum(len(bytes.fromhex(w)) for w in optical.values()) // 2
        for sign in (-1, 0, 1):
            mesh, ids = setup(width, turn, sign, "flight", donor)
            quiet = SP["Settlement"](mesh).advance()
            result[f"{turn}/{sign}/blank"] = dict(
                panel=census(quiet, ids, tested), science={}
            )
            for arm in ("flight", "direct", "miss"):
                mesh, ids = setup(width, turn, sign, arm, donor)
                stocks = mesh.stock.copy()
                stocks[ids[launch if arm == "direct" else 1940]] += 1
                bank = SP["Settlement"](replace(mesh, stock=stocks))
                # One unmarked payable surplus, so only one payer can issue
                # each half-service. Direct B is on the other register lane.
                if arm == "miss":
                    bank.advance()
                elif arm == "flight":
                    bank.advance(limit=hops + len(rail))
                else:
                    bank.advance(limit=2)
                if arm != "miss":
                    assert bank.credit[ids[T]] == 1 and bank.debit[ids[T]] == 0
                    inlet = census(bank, ids, tested)
                    bank.advance(limit=1)
                    assert bank.debit[ids[T]] == 1
                else:
                    inlet = None
                result[f"{turn}/{sign}/{arm}"] = dict(
                    science=book(bank), panel=census(bank, ids, tested), inlet=inlet
                )
    return {"reporters": reports, "trials": result}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing book.")
    for filename, donors in (("books.json.gz", (None,)), ("held.json.gz", (B, A))):
        panels = []
        for donor in donors:
            data = acquire(2, donor)
            assert data == acquire(3, donor)
            panels.append(data)
        public = panels[0] if len(panels) == 1 else dict(zip(donors, panels))
        raw = json.dumps(public, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / filename
        if sys.argv[1:] and not path.exists():
            path.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    print(
        "All 72 optical, charge and control exposures match on physical collars two and three."
    )
