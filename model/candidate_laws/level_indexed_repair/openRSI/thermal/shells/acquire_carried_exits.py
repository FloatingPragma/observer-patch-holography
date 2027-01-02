"""Renewed apertures with a fixed launch. See CARRIED_PLAN.md."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PLAN = "28bbbd2671b763411eaad6183585713379aa2d6baa1d14a3bd9657d7d2663a67"
A = run_path(str(HERE / "acquire_exit_work.py"))
G = run_path(str(HERE / "contact_chart.py"))
PATH = HERE / "carried_exits.json.gz"
CASES = ((1739,), (1574,), (), (1350,), (1852,), (1350, 1852))
C = 1338
RING = (1116, 1120, 1334, 1342, 1576, 1580)
ARMS = ((C,) * 6, RING, RING[::-1], RING[:-1] + (C,))


def devices(links):
    """Map each central station and its door zero to each shifted apparatus."""
    xy, _ = G["chart"](links, C, 22)
    labels = {p: u for u, p in xy.items()}
    core = {u for u, x in xy.items() if G["norm"](x) <= 196}
    assert len(core) == 481
    table = {}
    for c in (C, *RING):
        moved = {u: labels[G["add"](xy[u], xy[c])] for u in core}
        rim = {w for v in moved.values() for w in links[v]} - set(moved.values())
        assert rim <= links.keys()
        offsets = {}
        for u, v in moved.items():
            src = [moved.get(w) for w in links[u]]
            dest = [None if w in rim else w for w in links[v]]
            [k] = [i for i in range(3) if src == (dest * 2)[i : i + 3]]
            offsets[u] = k
        table[c] = (moved, offsets, rim)
    return table


def acquire():
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from engine import Settlement
    from opening import prepare

    assert sha256((HERE / "CARRIED_PLAN.md").read_bytes()).hexdigest() == PLAN
    sink, links, hand, _, loads, _, stored = A["A"]["load"]()
    lab = devices(links)
    data = []
    for rev, trials in stored:
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert sink == a.sink and all(
            list(a.near[u]) == links[u] and a.hand[u] == hand[u] for u in links
        )
        doors, _ = A["LAB"]["start"](links, hand, loads, trials, "low", False)
        zero = np.zeros_like(a.stock)
        for back in (False, True):

            def run(initial, centres, sources):
                phase = initial.copy()
                records = []
                for c in centres:
                    moved, offset, rim = lab[c]
                    for s in sources:
                        assert s in moved.values()
                        stock = a.stock.copy()
                        stock[sorted(rim)] = 0
                        stock[s] += 1
                        h = a.hand.copy()
                        for u, v in moved.items():
                            h[v] = (phase[u] + offset[u]) % 3
                        b = Settlement(replace(a, stock=stock, hand=h))
                        b.advance(reverse=back)
                        assert b.settled
                        records.append(A["pairs"](b, zero, links, s))
                        phase = {
                            u: (int(b.hand[v]) - offset[u]) % 3
                            for u, v in moved.items()
                        }
                return phase, records

            results = []
            for sites in CASES:
                phase, pre = run(doors, (C,) * 3, sites)
                arms = [run(phase, centres, sites)[1] for centres in ARMS]
                print(rev, back, sites, [sum(map(len, st)) // 4 for st in arms])
                results.append([pre, arms])
            if back:
                assert data[-1] == [rev, results]
            else:
                data.append([rev, results])
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a new archive.")
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if sys.argv[1:]:
        with PATH.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(PATH.read_bytes()) == raw
