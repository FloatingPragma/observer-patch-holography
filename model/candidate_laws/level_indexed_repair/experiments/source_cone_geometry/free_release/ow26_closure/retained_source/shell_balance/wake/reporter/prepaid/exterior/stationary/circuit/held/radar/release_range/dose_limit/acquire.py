"""384-grant purchases on the two original paid flights, and integer graph-solve witnesses."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
DOSE = 384
SCALE = 2**42


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def graph(mesh, names, loc, hubs):
    n = mesh.sink
    near = mesh.near[:n].astype(int)
    source, slot = np.where(near < n)
    a = coo_matrix(
        (np.ones(len(source)), (source, near[source, slot])), shape=(n, n)
    ).tocsc()
    assert (a != a.T).nnz == 0
    solve = splu(3 * eye(n, format="csc") - a)
    barrier = np.rint(8 * solve.solve(np.ones(n))).astype(np.int64)
    cols = {}
    for h in hubs:
        e = np.zeros(n)
        e[loc(h)] = 1
        cols[h] = np.rint(SCALE * solve.solve(e)).astype(np.int64).tolist()
    return dict(
        names=names,
        near=near.tolist(),
        barrier=barrier.tolist(),
        columns=cols,
        scale=SCALE,
    )


def acquire(width):
    from engine import Settlement
    from continuation import reserve, advance_reserved

    rig = OLD["LAB"]["RIG"]["prepare"](width)
    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for h, k in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + k) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), mask=base.mask.copy(), hand=hand)
    ).advance()
    names = [2 * h + i for h in mesh.names for i in (0, 1)]
    stations = [20, 115, 124, c]
    watched = sorted(
        set(stations)
        | {names[i] for h in stations for i in mesh.near[loc(h)] if i != mesh.sink}
    )
    roster = {h: OLD["RADAR"]["ROSTER"](mesh, h) for h in watched}
    source = OLD["CARRIER"]
    previous = load(HERE.parent / "books.json.gz")

    def give(bank, h, n):
        work = [loc(h)] * n if n else []
        branch = reserve(bank, work)
        advance_reserved(branch, work)
        assert branch.settled
        return branch

    def tape(b, e):
        return {
            str(h): e.words(loc(h))[int(b.credit[loc(h)] + b.debit[loc(h)]) :]
            .tobytes()
            .hex()
            for h in watched
        }

    def complete(b, e):
        return {
            h: w.hex() for h, w in OLD["RADAR"]["PRIORITY"]["FRESH"](b, e, mesh).items()
        }

    rows = {}
    for arm, n in (("C3", 3), ("blank", 0)):
        donor = source["rows"][arm]["donor"]
        work = [loc(donor)] * n
        bank = reserve(base, work)
        bank.mask[loc(donor)] = 1
        for h in (b, c):
            bank.mask[loc(h)] = 2
        for h in source["guards"]:
            bank.mask[loc(h)] |= 4
        advance_reserved(bank, work)
        setup = source["rows"][arm]["modes"]["route"]["formation"]
        assert complete(base, bank) == {
            h: setup["cut"].get(h, "") + setup["rest"].get(h, "")
            for h in setup["cut"].keys() | setup["rest"].keys()
        }
        ray = reserve(bank, [loc(20)])
        ray.mask[loc(20)] |= 16
        advance_reserved(ray, [loc(20)], limit=0)
        start = int(ray.debit.sum())
        frames = []
        last = bank
        for k in range(3):
            assert int(ray.debit.sum()) == start + k
            orig = previous["rows"][arm + "/0/20"][k]
            leg = complete(last, ray)
            assert leg == orig["leg"]
            local = {
                str(h): [int(f[loc(h)]) for f in (ray.hand, ray.credit, ray.debit)]
                for h in watched
            }
            quiet = give(ray, None, 0)
            control = tape(ray, quiet)
            assert all(
                orig["survey"]["blank"][h] == v
                and orig["survey"]["local"][h] == local[h]
                for h, v in control.items()
            )
            cols = {}
            for h in stations:
                trial = give(ray, h, DOSE)
                cols[str(h)] = tape(ray, trial)
            frames.append(dict(leg=leg, blank=control, local=local, columns=cols))
            last = reserve(ray, [])
            while k < 2 and int(ray.debit.sum()) == start + k:
                assert not ray.settled
                ray.advance(limit=1)
        ray.advance()
        assert (
            complete(bank, ray)
            == source["rows"][arm]["modes"]["route"]["arms"]["20"]["words"]
        )
        rows[arm] = frames
    return dict(
        stations=stations,
        roster=roster,
        rows=rows,
        graph=graph(mesh, names, loc, stations),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {str(w): acquire(w) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Both native collars match both original flights and the held paid surveys.")
