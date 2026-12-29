"""Compare the four ordinary source preparations at registered local record cuts."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PAGES = HERE.parents[3]
LAB = run_path(str(PAGES / "acquire.py"))
ARMS = ("00", "01", "10", "11")


def mount(width):
    """Return a common instrument and a bank for each cut and paid-source choice."""
    from continuation import advance_reserved, reserve
    from engine import Settlement

    panel = LAB["read"](PAGES / "books.json.gz")[str(width)]
    src = LAB["read"](PAGES.parent / "books.json.gz")["2"]
    mesh, loc, _ = LAB["RIG"]["opening"](0, 1, width)
    mask = mesh.mask.copy()
    for home, m in panel["settings"]["both"]["marks"].items():
        mask[loc(int(home))] = m
    mesh = replace(mesh, mask=mask)
    homes = [2 * h + j for h in mesh.names for j in (0, 1)]
    medium = ["formation", "jobs", "before", "first", "settled"]
    cuts = {name: {} for name in medium}

    def give(parent, sites, limit=-1):
        addresses = [loc(h) for h in sites]
        child = reserve(parent, addresses)
        advance_reserved(child, addresses, limit=limit)
        return child

    primed = give(Settlement(mesh).advance(), src["hubs"])
    path = panel["path"]
    w = path[len(path) // 2]
    for arm in ARMS:
        sites = [
            h
            for bit, hub, group in zip(arm, src["hubs"], src["groups"], strict=True)
            for h in ([hub] * 3 if bit == "1" else group)
        ]
        bank = give(primed, sites)
        cuts["formation"][arm] = bank
        bank = give(bank, src["hubs"])
        cuts["jobs"][arm] = bank
        bank = give(bank, [h for h in panel["callers"] for _ in range(4)])
        for i in range(9):
            if i == 8:
                cuts["before"][arm] = bank
            bank = give(
                bank,
                [h for h in (path[i], path[-1 - i]) for _ in range(4)],
                limit=0 if i == 8 else -1,
            )
        assert bank.credit[loc(w)] == 0
        while not bank.credit[loc(w)]:
            assert not bank.settled
            bank.advance(limit=1)
        assert bank.credit[loc(w)] == 1 and not bank.remaining
        cuts["first"][arm] = bank
        cuts["settled"][arm] = give(bank, [])
    return dict(
        src=src, panel=panel, mesh=mesh, loc=loc, homes=homes, give=give, cuts=cuts, w=w
    )


def capture(width):
    lab = mount(width)
    mesh, loc, homes, give, cuts = (
        lab[key] for key in ("mesh", "loc", "homes", "give", "cuts")
    )
    roster = {
        str(h): {
            "doors": [homes[j] if j < mesh.sink else None for j in mesh.near[loc(h)]],
            "incoming": [
                homes[j] if 0 <= j < mesh.sink else None for j in mesh.priority[loc(h)]
            ],
        }
        for h in homes
    }

    def words(start, end):
        a = start.credit + start.debit
        b = end.credit + end.debit
        return {
            str(homes[k]): end.words(k)[int(a[k]) :].tobytes().hex()
            for k in np.flatnonzero(a != b)
        }

    def projection(c):
        # Keep the whole working arrays plus the collector entry, in roster order.
        # Absolute service count is a diagnostic. Only its parity selects the lane.
        return dict(
            stock=c.stock.tolist(),
            hand=c.hand.tolist(),
            mask=c.mask.tolist(),
            progress=c.progress.tolist(),
            pending=dict(c.remaining),
        )

    early = {}
    signatures = {}
    for name, banks in cuts.items():
        ref = banks["00"]
        changed = {}
        classes = {}
        for field in (
            "stock",
            "hand",
            "mask",
            "page",
            "known",
            "credit",
            "debit",
            "sent",
            "offer",
            "ack",
            "direct",
            "first",
        ):
            vals = [getattr(b, field) for b in banks.values()]
            classes[field] = len({a.tobytes() for a in vals})
            different = np.any(np.stack([a != vals[0] for a in vals]), axis=0)
            if field in (
                "stock",
                "hand",
                "mask",
                "credit",
                "debit",
                "sent",
                "page",
                "known",
            ):
                if different.ndim > 1:
                    different = np.any(different, axis=1)
                changed[field] = [
                    homes[k] for k in np.flatnonzero(different) if k < mesh.sink
                ]
        changed["compact_prefix"] = [
            h
            for k, h in enumerate(homes)
            if any(not np.array_equal(b.words(k), ref.words(k)) for b in banks.values())
        ]
        # front is capacity-padded. Compare the part actually received by
        # the two registered clock observers, including the prefix length.
        classes["front"] = len(
            {
                tuple(
                    b.front[j, : int(b.credit[k])].tobytes()
                    for j, k in enumerate((0, mesh.bea))
                )
                for b in banks.values()
            }
        )
        signatures[name] = dict(
            classes=classes,
            changed=changed,
            projected={arm: projection(b) for arm, b in banks.items()},
        )
    peer = roster["1"]["incoming"][1]
    for arm, bank in cuts["formation"].items():
        records = {}
        for name, stages in (
            ("both", [[1, peer]]),
            ("one", [[1]]),
            ("peer", [[peer]]),
            ("pilot first", [[3, 3], [1, peer]]),
            ("pilot last", [[1, peer], [3, 3]]),
        ):
            old = bank
            frames = []
            for grants in stages:
                nxt = give(old, grants)
                frames.append(words(old, nxt))
                old = nxt
            records[name] = frames
            if name == "pilot first":
                control = old
            if name == "pilot last":
                for field in ("stock", "hand", "debit", "credit", "sent"):
                    assert np.array_equal(getattr(control, field), getattr(old, field))
        early[arm] = records
    stages = {}
    feedback = {}
    for arm in ARMS:
        first = cuts["first"][arm]
        final = cuts["settled"][arm]
        assert all(not b.remaining for b in cuts["first"].values())
        stages[arm] = {
            "to_first": words(cuts["before"][arm], first),
            "rest": words(first, final),
        }
        # Let W operate its instrument on fresh books. The condition uses
        # its first subsequent incoming door, without reading its earlier pages.
        feedback[arm] = {}
        for n in (2, 4):
            old = first
            one = give(first, [lab["w"]] * n, limit=0)
            while one.credit[loc(lab["w"])] == first.credit[loc(lab["w"])]:
                assert not one.settled
                one.advance(limit=1)
            a = words(old, one)
            raw = bytes.fromhex(a.get(str(lab["w"]), ""))
            fresh = next(op % 8 for op in raw if 3 <= op % 8 < 6)
            grants = [lab["w"]] * (2 if fresh == 5 else 1)
            two = give(one, grants)
            feedback[arm][str(n)] = {
                "first": a,
                "next_budget": len(grants),
                "next": words(one, two),
            }
    return dict(
        homes=homes,
        roster=roster,
        active=mesh.active.tolist(),
        signatures=signatures,
        early=early,
        stages=stages,
        feedback=feedback,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {str(w): capture(w) for w in (3, 5)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both exact first-receipt cuts, unchanged distinct source books and disjoint pilot controls reproduced."
    )
