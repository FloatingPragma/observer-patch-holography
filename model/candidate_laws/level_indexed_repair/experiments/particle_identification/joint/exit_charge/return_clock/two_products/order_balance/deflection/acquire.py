"""Send each directly arriving surplus to an exterior monitor on the same paired release."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
S, LAB, RING, RIM, PROBE = (OLD[k] for k in ("S", "LAB", "RING", "RIM", "PROBE"))
NATIVE = OLD["TRI"]["PAIR"]["NATIVE"]


def acquire(width):
    mesh, ids, stock = LAB["apparatus"](width)
    names = {j: u for u, j in ids.items()}
    groups = []
    for rev in (0, 1):
        priority = mesh.priority.copy() if not rev else np.sort(mesh.near, axis=1)
        priority[priority == mesh.sink] = -1
        roster, rows = {}, {}

        def phase(b, grants):
            choices = [ids[u] for u in grants]
            child = S.reserve(b, choices)
            before = NATIVE["counts"](child)
            S.advance_reserved(child, choices)
            assert child.settled
            raw = NATIVE["delta"](child, before)
            for u in map(int, raw):
                peers = (
                    S.chart(u),
                    tuple(names[j] for j in child.priority[ids[u]] if j >= 0),
                )
                assert roster.setdefault(u, peers) == peers
            return child, raw

        for i in (3, 4):
            a, d = RING[i], RIM[i]
            left, right, back = S.chart(d)
            assert back == a and set((left, right)).isdisjoint(RING + RIM)
            for mode in ("early", "late", "preset", "quiet"):
                hand = np.zeros_like(mesh.hand)
                hand[[ids[u] for u in RING]] = OLD["HANDS"]
                hand[ids[d]] = int(mode == "preset")
                cold = S.Settlement(
                    replace(mesh, stock=stock, hand=hand, priority=priority)
                ).advance()
                for order in ("first", "second"):
                    prior = [] if order == "first" else [RING[7 - i]] * 2
                    base, previous = phase(cold, prior)
                    for on in (0, 1):
                        # Early and late give exactly two external units at d.
                        # For the preset sham match the early holdings and ready
                        # direction without sending its conditioning ticket.
                        grant = {
                            "early": [d, d],
                            "late": [d],
                            "preset": [d, left],
                            "quiet": [d],
                        }[mode]
                        ready, prep = phase(base, grant)
                        sites = (*RIM, left, right)

                        def price(bank):
                            return PROBE["prices"](
                                bank, ids, sites, roster, through_cost=True
                            )

                        admission = price(ready)
                        done, flight = phase(ready, [a, a] * on)
                        outcome = price(done)
                        final, tail = phase(done, [d] if mode == "late" else [])
                        rows[f"{i}/{order}/{mode}/{on}"] = dict(
                            previous=previous,
                            prep=prep,
                            admission=admission,
                            flight=flight,
                            outcome=outcome,
                            late=tail,
                        )
        groups.append(dict(roster=roster, rows=rows))
    return groups


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    data = acquire(3)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Matched all 64 paired-source exposures on physical collars 3 and 6.")
