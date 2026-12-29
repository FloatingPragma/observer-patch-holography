"""Trace a single freely moving work difference to one of two fixed catchers."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
flags = runpy.run_path(str(HERE.parent / "geometry.py"))
star, Settlement = flags["star"], flags["Settlement"]
from opening import prepare  # noqa: E402
from continuation import reserve, advance_reserved  # noqa: E402

lab = runpy.run_path(
    str(HERE.parents[2] / "matter/signed/repeated_incidence/acquire.py")
)
mounted, counts, delta = (lab[k] for k in ("mounted", "counts", "delta"))


def measure(level):
    base = prepare(level, stock=1)
    loc = {h: i for i, h in enumerate(base.names)}
    _, ring, _ = star(level, 0)
    source = 2 * loc[ring[0]]
    relays = [2 * loc[ring[j]] + 1 for j in (1, -1)]
    catches = [2 * loc[ring[j]] for j in (2, -2)]
    sites = [source, *relays, *catches]
    assert len(set(sites)) == 5

    def physical(u):
        return None if u < 0 or u == base.sink else 2 * base.names[u // 2] + u % 2

    def aim(hand, u, v):
        hand[u] = base.near[u].tolist().index(v)

    roster = {}
    index = {physical(u): u for u in range(base.sink)}

    def tickets(bank, old):
        words = delta(bank, old)
        for name in words:
            u = index[int(name)]
            roster[name] = [
                [physical(int(i)) for i in chart[u]]
                for chart in (base.near, base.priority)
            ]
        return words

    def prices(bank):
        out = {}
        for u in sites:
            child = reserve(bank, {u: 2})
            old = counts(child)
            for grants in range(3):
                if grants:
                    advance_reserved(child, {u: 1}, limit=0)
                status = mounted(child, [u])
                if status == 0:
                    break
                assert status == 8 and grants < 2
            out[physical(u)] = [grants, tickets(child, old)]
        return out

    result = {}
    for i in range(2):
        hands = np.zeros_like(base.hand)
        for site in sites:
            hands[site] = next(
                k for k, other in enumerate(base.near[site]) if other != base.sink
            )
        aim(hands, source, relays[i])
        for b, c in zip(relays, catches, strict=True):
            aim(hands, b, c)
        for name, grant in (
            ("source", source),
            ("direct+", catches[0]),
            ("direct-", catches[1]),
            ("park", source ^ 1),
        ):
            stock = np.zeros_like(base.stock)
            stock[[source, *relays]] = 1
            stock[grant] += 1
            bank = Settlement(
                replace(base, hand=hands, stock=stock, mask=np.zeros_like(base.mask))
            )
            old = counts(bank)
            snapshots = [prices(bank)]
            for _ in range(2):
                bank.advance(limit=1)
                snapshots.append(prices(bank))
            words = tickets(bank, old)
            bank.advance()
            assert bank.settled and words == tickets(bank, old)
            result[f"{i}/{name}"] = dict(
                grant=physical(grant), prices=snapshots, words=words
            )
    # Record even a quiet site's contact chart for the graph-distance check.
    for u in sites:
        roster[str(physical(u))] = [
            [physical(int(i)) for i in chart[u]] for chart in (base.near, base.priority)
        ]
    return dict(sites=[physical(u) for u in sites], roster=roster, cases=result)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(
        {level: measure(level) for level in (1, 4, 202)},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / "parked.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "24 matched releases, direct deposits and spectator controls on three charts."
    )
