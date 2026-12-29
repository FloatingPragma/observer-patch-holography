"""Bracket a free signed passage with two clock payments outside its three science tickets."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
PRIOR, RING, RIM, S, SERVICE = (
    LAB[k] for k in ("PRIOR", "RING", "RIM", "S", "SERVICE")
)


def acquire(width, roundtrips=False, *, after_trial=None):
    """Replay the original banks and optionally visit a completed trial."""
    mesh, ids, stock = PRIOR["apparatus"](width)
    roster, rows = {}, {}
    names = {i: u for u, i in ids.items()}

    def read(b, start):
        entries = SERVICE["delta"](b, start)
        for key in entries:
            u = int(key)
            peers = (S.chart(u), tuple(names[j] for j in b.priority[ids[u]] if j >= 0))
            assert roster.setdefault(u, peers) == peers
        return entries

    def mount(b, u):
        start = SERVICE["counts"](b)
        assert SERVICE["mounted"](b, [ids[u]]) == 0
        return read(b, start)

    def panel(b):
        return PRIOR["PROBE"]["prices"](
            b, ids, (*RING, *RIM), roster, through_cost=True
        )

    for i in (0, 3):
        a, middle, tip = RING[i : i + 3]
        pilot = RIM[i + 1]
        driver = S.chart(pilot)[0]
        for route in ("return", "divert"):
            hand = np.zeros_like(mesh.hand)
            for j, u in enumerate(RING):
                aim = RING[(j + (1 if j % 3 < 2 else -1)) % 6]
                if j == i + 2 and route == "divert":
                    aim = RIM[j]
                hand[ids[u]] = S.chart(u).index(aim)
            for pilot_on in (0, 1) if roundtrips else (1,):
                hand[ids[pilot]] = (S.chart(pilot).index(middle) + (1 - pilot_on)) % 3
                hand[ids[driver]] = (S.chart(driver).index(pilot) + (1 - pilot_on)) % 3
                opening = stock.copy()
                opening[ids[middle]] = 1 - pilot_on
                opening[ids[pilot]] = opening[ids[driver]] = 1 - pilot_on
                cold = S.Settlement(replace(mesh, stock=opening, hand=hand)).advance()
                assert cold.settled and not SERVICE["counts"](cold).any()
                for source in (0, 1):
                    b = S.reserve(
                        cold,
                        {
                            ids[driver]: 5 * pilot_on,
                            ids[pilot]: (3 - roundtrips) * pilot_on,
                            ids[a]: source,
                        },
                    )
                    first = []
                    if pilot_on:
                        S.advance_reserved(b, {ids[driver]: 2, ids[pilot]: 1}, limit=0)
                        first = [mount(b, driver), mount(b, pilot)]
                    S.advance_reserved(b)
                    baseline = panel(b)
                    assert not np.any(b.stock[b.a.active] > 1) and b.settled
                    S.advance_reserved(b, {ids[a]: source}, limit=0)
                    admission = panel(b)
                    cuts = []
                    for _ in range(3):
                        start = SERVICE["counts"](b)
                        for half_visit in range(2 * mesh.sink + 1):
                            if b.settled:
                                break
                            b.advance(limit=1)
                            if np.any(SERVICE["counts"](b) != start):
                                break
                        entries = read(b, start)
                        if not entries:
                            assert not source and b.settled
                            break
                        assert source
                        cuts.append(dict(entries=entries, panel=panel(b)))

                    def acknowledge(marker):
                        # The apparatus releases this program only on the middle's
                        # expected receipt. Every grant belongs to the service
                        # phase following the complete science prefix.
                        nonlocal b
                        if not marker:
                            return []
                        [last_receipt] = [
                            int(raw, 16)
                            for u, raw in marker.items()
                            if int(u) == middle
                        ]
                        assert (
                            last_receipt >= 3
                            and b.priority[ids[middle], last_receipt - 3] == ids[pilot]
                        )
                        issues = []
                        for _ in range(3):
                            start = SERVICE["counts"](b)
                            code = SERVICE["mounted"](b, [ids[middle]])
                            granted = 0
                            if code == 8:
                                b = S.reserve(b, [ids[middle]])
                                S.advance_reserved(b, [ids[middle]], limit=0)
                                assert SERVICE["mounted"](b, [ids[middle]]) == 0
                                granted = 1
                            else:
                                assert code == 0
                            entries = read(b, start)
                            issues.append([granted, entries])
                            if str(pilot) in entries:
                                return issues
                        raise AssertionError("No matching acknowledgment")

                    ack1 = (
                        acknowledge(first[-1] if first else None) if roundtrips else []
                    )
                    last = []
                    if pilot_on:
                        S.advance_reserved(
                            b, {ids[driver]: 3, ids[pilot]: 2 - roundtrips}, limit=0
                        )
                        last = [mount(b, driver) for _ in range(3)] + [
                            mount(b, pilot) for _ in range(3)
                        ]
                    ack2 = acknowledge(last[-1] if last else None) if roundtrips else []
                    assert not b.remaining
                    key = f"{i}/{route}/{source}"
                    row = dict(
                        opening=first,
                        baseline=baseline,
                        admission=admission,
                        cuts=cuts,
                        closing=last,
                    )
                    if roundtrips:
                        key += f"/{pilot_on}"
                        row.update(ack1=ack1, ack2=ack2)
                    rows[key] = row
                    if after_trial is not None:
                        after_trial(key, b, ids, pilot, mount)
    return json.dumps(
        dict(roster=roster, rows=rows), sort_keys=True, separators=(",", ":")
    ).encode()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    p.add_argument(
        "--roundtrips",
        action="store_true",
        help="Request dated acknowledgments after the science prefix.",
    )
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    raw = acquire(3, args.roundtrips)
    assert raw == acquire(6, args.roundtrips)
    path = HERE / ("roundtrips.json.gz" if args.roundtrips else "outer-books.json.gz")
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reproduced both signed three-ticket passages, controls and closing marks on physical collars 3 and 6."
    )
