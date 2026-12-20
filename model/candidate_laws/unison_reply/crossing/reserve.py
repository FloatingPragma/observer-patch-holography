"""Check the inferred price rule on ordinary previously reserved L0 starts."""

from fractions import Fraction
import json
from pathlib import Path
import sys

import numpy as np

from .. import front, packet
from . import memory
from .predict import HERE

BOOK, DATA = HERE / "reserve_receipts.json", HERE / "reserve.npz"
STARTS = range(2010001, 2010007)


def pins():
    return dict(
        **packet.pin(),
        source=packet.digest(packet.BOOK),
        checks={
            k: packet.digest(HERE / k)
            for k in ("RESERVE.md", "memory.py", "memory.json", "reserve.py")
        },
        runner=packet.digest(packet.HERE / "packet.py"),
    )


def generate(repo):
    cases, arrays = {}, {}
    with packet.collider(repo) as base:
        for s in STARTS:
            for tag in ("reply", "thread"):
                key = tag + str(s)
                cases[key], arr = packet.settle(base, s, control=tag == "thread")
                arrays.update({key + "_" + k: v for k, v in arr.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=cases), arrays)


def load():
    meta = json.loads(BOOK.read_text())
    cases = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or len(cases) != 2 * len(
        STARTS
    ):
        raise ValueError("changed trial set")
    with np.load(DATA, allow_pickle=False) as f:
        for s in STARTS:
            pair = {}
            for tag in ("reply", "thread"):
                key = tag + str(s)
                pair[tag] = packet.unpack(f, key)
                seals = cases[key]["seals"]
                if (
                    cases[key]["law"] != "unison_" + tag
                    or cases[key]["writes"] != len(pair[tag][2])
                    or [z["receiver"] for z in seals] != [0, 19]
                    or seals[0]["active_sha256"] != seals[1]["active_sha256"]
                ):
                    raise ValueError("mismatched receivers")
            yield str(s), pair


def first(a, b):
    mismatches = np.flatnonzero((a != b).reshape(len(a), -1).any(axis=1))
    return int(mismatches[0]) + 1 if len(mismatches) else None


def compare(pair):
    i, t, h = pair["reply"]
    j, u, g = pair["thread"]
    for key in ("initial_loads", "ballots", "faces", "partners", "neighbors"):
        if i[key] != j[key]:
            raise ValueError("different initial conditions")
    n = min(len(h), len(g))
    if not n:
        if len(h) != len(g):
            raise ValueError("different opening stop")
        return dict(common=0)
    mesh = front.field.layout(i)
    a, b = front._words(i)[:n], front._words(j)[:n]
    x, y = [front._gains(mesh, w, v["lab"][:n]) for w, v in [(a, t), (b, u)]]
    r = first(t["lab"][:n], u["lab"][:n])
    m = first(x, y)
    stop = r - 1 if r else n
    for c in t:
        np.testing.assert_array_equal(t[c][:stop], u[c][:stop])
    np.testing.assert_array_equal(a[:stop], b[:stop])
    np.testing.assert_array_equal(h[:stop], g[:stop])
    out = dict(
        common=n, order=r, gain=m, read_mask=first(abs(h[:n]), abs(g[:n])), edges=[]
    )
    if m is not None:
        # The impulse at this first divergence has a common earlier field.
        np.testing.assert_allclose(
            t["close"][m - 1] - u["close"][m - 1],
            x[m - 1] - y[m - 1],
            rtol=0,
            atol=1e-10,
        )
        for e in np.flatnonzero(x[m - 1] != y[m - 1]):
            out["edges"].append(
                dict(
                    edge=mesh.pair[e].tolist(),
                    gain=int(x[m - 1, e] - y[m - 1, e]),
                    meter=float(t["close"][m - 1, e] - u["close"][m - 1, e]),
                )
            )
    if not r and len(h) != len(g):
        raise ValueError("unexplained stop")
    return out


def report():
    b = json.loads((HERE / "memory.json").read_text())["costs"]
    costs = {int(k): Fraction(v) for k, v in b.items()}
    same = dict.fromkeys(costs, Fraction(1, 2))
    results = {}
    for key, pair in load():
        result = compare(pair)
        for name, arm in pair.items():
            size, bad = memory.check(arm, costs)
            result[name] = dict(
                writes=len(arm[2]),
                lists=size,
                ternary_bad=bad,
                constant_bad=memory.check(arm, same)[1],
            )
        results[key] = result
    return dict(sha256=packet.digest(BOOK), cases=results)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        generate(Path(sys.argv[1]))
    print(json.dumps(report(), indent=1))
