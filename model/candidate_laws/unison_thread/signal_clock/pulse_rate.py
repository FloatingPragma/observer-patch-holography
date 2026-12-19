"""Refine the information bound using actual incident opening pairs only."""

from pathlib import Path
import json
import sys

import numpy as np
from flint import acb_mat, arb, ctx

from ...unison_loom import reader as loom
from ..source_release import angle_bound as port
from . import rate

link = rate.link
HERE = Path(__file__).parent
FILE = HERE / "rate_openings.npz"


def addresses(info, data):
    layout = loom.layout(dict(info, partners=data["labels"][0].tolist()))
    assert tuple(layout.pair[328]) == rate.B
    edges = np.where(np.isin(layout.pair, rate.B).any(axis=1))[0]
    assert len(edges) == 5
    return edges, layout


def extract(root, dest):
    info, data = link.packet.load()
    summary = link.receipts(info, data, root)
    folder = root / link.packet.KEY
    log = json.loads((folder / "home.json").read_bytes())
    edges, _ = addresses(info, data)
    with np.load(folder / "pass.npz") as a, np.load(folder / "versions.npz") as b:
        sample = log, dict(a), dict(b)
    pairs = None
    for stamp in summary["receivers"]:
        _, tape, _, receipt = link.packet.law.deliver(*sample, stamp["receiver"])
        if receipt != stamp:
            raise ValueError("seal")
        view = np.stack([tape[name][:188, edges] for name in ("lo", "hi")], axis=2)
        if pairs is not None:
            np.testing.assert_array_equal(pairs, view)
        pairs = view
    np.savez_compressed(dest, edges=edges, opening=pairs)


def recovered(rows, data):
    words, sign = data["words"], data["sign"]
    mates = link.certify.mates(data["labels"], words, sign)
    for r in rows:
        if not r["active"]:
            continue
        t, h = r["write"], r["home"]
        a, x, _ = link.previous_reset(t, h, words, mates, sign)
        first = r["turns"][0][0]
        last = r["turns"][-1][0]
        path = link.trace(a, x, words, mates, sign)
        if path["release"] != (t, h, r["sign"]):
            raise ValueError("wrong lineage")
        if a and x in rate.B and all(hop[0] >= last for hop in path["hops"]):
            if r["turns"] != [(u, x) for u in range(max(18, a + 1), last + 1)]:
                raise ValueError("changed exposure")
            yield r, (a, x, first, last)
        else:
            yield r, None


def report(path=FILE):
    info, data = link.packet.load()
    edges, layout = addresses(info, data)
    result = rate.analyze()
    with np.load(path) as z:
        np.testing.assert_array_equal(z["edges"], edges)
        openings = z["opening"]
        if openings.shape != (188, 5, 2) or not np.isfinite(openings).all():
            raise ValueError("wrong pulses")
    lookup = {
        tuple(layout.pair[i]): (k, int(layout.port[i])) for k, i in enumerate(edges)
    }
    records = []
    bits = 384
    with ctx.workprec(bits):
        step = port.turn()
        slow = port.turn(arb(170) / 171)
        generators = {j: port.generator(j) for j in (0, 1, 5)}
        prepared = acb_mat([[1], [0], [0], [1], [0]]) * (1 / arb(2).sqrt())
        cost = arb.pi() / 6 * ((3 + arb(5).sqrt()) / 2) / (2 * 171)
        joint = arb(1)
        for r, known in recovered(result["endpoints"], data):
            k = len(r["turns"])
            lower = (cost * k).cos()
            if not lower > 0:
                raise ArithmeticError("turn budget")
            if known:
                a, x, first, last = known
                # Up to and including the last affected free step. All later
                # pulses, swaps and transports are common unitary actions.
                u = v = prepared
                for t in range(a + 1, last + 1):
                    u = step * u
                    v = (slow if t >= first else step) * v
                    if t == last:
                        break
                    for peer in data["labels"][t - 1, x]:
                        i, j = lookup[tuple(sorted((x, int(peer))))]
                        lo, hi = map(lambda z: arb(float(z)), openings[t - 1, i])
                        z = (lo - hi) / (2 * arb(3).sqrt())
                        turn = (
                            generators[j] * (port.IM * (z if x < peer else -z))
                        ).exp()
                        u, v = turn * u, turn * v
                overlap = abs(sum(u[j, 0].conjugate() * v[j, 0] for j in range(5)))
                if not overlap.rad() < arb("1e-20"):
                    raise ArithmeticError("increase precision for longer paths")
                if overlap > lower:
                    lower = overlap
            joint *= lower
            records.append(
                dict(
                    write=r["write"],
                    home=r["home"],
                    k=k,
                    segment=known,
                    affinity_floor=int((lower * 10**10).lower().floor().unique_fmpz()),
                )
            )
        tv = (1 - joint**2).sqrt()
        if not tv < arb(34) / 100:
            raise ArithmeticError("expected to improve the previous bound")
        return dict(
            active=result["delivery"]["active_sha256"],
            sha256=link.packet.digest(path),
            precision=bits,
            reads=len(records),
            tracked=sum(bool(m["segment"]) for m in records),
            joint_min=int((joint * 10**10).lower().floor().unique_fmpz()),
            tv_max=int((tv * 10**10).upper().ceil().unique_fmpz()),
            units=1e-10,
            records=records,
        )


if __name__ == "__main__":
    path = FILE
    if len(sys.argv) > 1:
        root, path = map(Path, sys.argv[1:])
        extract(root, path)
    print(json.dumps(report(path), indent=1))
