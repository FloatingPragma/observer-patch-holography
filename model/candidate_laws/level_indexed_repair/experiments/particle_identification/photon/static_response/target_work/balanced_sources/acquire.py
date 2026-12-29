"""Collect the local journals from continuing, equal-dose source mixtures."""

from collections import Counter
from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE.parent / "continuing" / "acquire.py"))
LAB, S, SERVICE = (BASE[k] for k in ("LAB", "S", "SERVICE"))
PROGRAMS = (
    (1, 3, 3, 3, 3),
    (2,) * 5,
    (5, 3, 3, 3, 3),
    (4,) * 5,
    (0, 2, 2, 2, 2),
    (1, 1, 1, 1, 3),
)


def acquire(width, *, deeper=False):
    archived = json.loads(
        gzip.decompress((HERE.parents[1] / "books.json.gz").read_bytes())
    )
    mesh, ids, _ = LAB["apparatus"](width)
    sites = archived["sites"]
    names = {j: u for u, j in ids.items()}
    deep_slots = (1, 3, 5) if deeper else ()
    children = [sites[12 + 2 * k] for k in deep_slots]
    for child in children:
        sites.extend(v for v in S.chart(child) if v not in sites)
    idx = [ids[u] for u in sites]
    chart = {
        str(u): [list(S.chart(u)), [names[v] for v in mesh.priority[j] if v >= 0]]
        for u, j in zip(sites, idx, strict=True)
    }
    assert all(chart[u] == row for u, row in archived["chart"].items())
    if deeper:
        settings = {"alternating": (list(range(6)), 432)}
    else:
        settings = {"near": ([], 40), "far": (list(range(6)), 770)}
        settings.update({str(k): ([k], 816) for k in range(6)})
        settings["1+5"] = ([1, 5], 693)
    campaigns = {}
    for key, (forward, dose) in settings.items():
        active = [*idx[:6], *(idx[6 + k] for k in forward), *(ids[u] for u in children)]
        stock = np.zeros_like(mesh.stock)
        stock[idx] = 1
        hands = np.zeros_like(mesh.hand)
        hands[idx[:12]] = archived["initial"]
        for child in children:
            doors = chart[str(child)][0]
            exit_door = next(k for k, v in enumerate(doors) if v in sites[24:])
            hands[ids[child]] = (exit_door + 1) % 3
        cold = S.Settlement(replace(mesh, stock=stock, hand=hands)).advance()
        assert cold.settled and not (cold.credit + cold.debit).any()
        budget = Counter(
            {
                idx[k]: dose * n
                for k, n in Counter(s for pattern in PROGRAMS for s in pattern).items()
            }
        )
        for backwards in (False, True):
            bank = S.reserve(cold, budget)
            records = []
            order = (
                list(reversed(range(len(PROGRAMS))))
                if backwards
                else list(range(len(PROGRAMS)))
            )
            for label in order:
                before = SERVICE["counts"](bank)
                grants = Counter(
                    {idx[k]: n * dose for k, n in Counter(PROGRAMS[label]).items()}
                )
                S.advance_reserved(bank, grants, limit=0)
                # Ordinary single-site payments. Park the designated collectors.
                # Rotate traversal order too, while allowing every eligible payer.
                scan = active[::-1] if backwards else active
                while True:
                    visit = [
                        j for j in scan for _ in range(min(3, int(bank.stock[j]) - 1))
                    ]
                    if not visit:
                        break
                    assert SERVICE["mounted"](bank, visit) == 0
                books = SERVICE["delta"](bank, before)
                assert set(books) <= set(chart) and not bank.stock[mesh.sink]
                records.append([label, books])
            assert not bank.remaining
            campaigns[f"{key}/{int(backwards)}"] = records
    result = dict(
        sites=sites,
        chart=chart,
        initial=archived["initial"],
        settings=settings,
        programs=PROGRAMS,
        campaigns=campaigns,
    )
    if deeper:
        result.update(children=children, initial=[int(hands[j]) for j in idx])
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for name, widths, deeper in (("books", (4, 6), False), ("held", (6, 8), True)):
        data = acquire(widths[0], deeper=deeper)
        assert data == acquire(widths[1], deeper=deeper)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        archive = HERE / f"{name}.json.gz"
        if sys.argv[1:] and not archive.exists():
            with archive.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(archive.read_bytes()) == raw
        print(name, "reproduces on collars", widths, flush=True)
