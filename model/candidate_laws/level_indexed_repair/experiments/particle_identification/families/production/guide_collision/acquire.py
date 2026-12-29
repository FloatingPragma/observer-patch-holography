"""Price a center turn while its two incident science routes are still held."""

import ctypes as ct
from dataclasses import replace
import gzip
import json
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
GUIDE = HERE.parents[3] / "outer_binding" / "guide_modes"
BASE = run_path(str(GUIDE / "acquire.py"))
Settlement, View, FIELDS, native = (
    BASE[k] for k in ("Settlement", "View", "FIELDS", "native")
)
N = 512


def measure(mesh, sites, opening, active, sources, local=0):
    """Both arms are admitted together. The center and all exterior contacts hold."""
    center = sites[15]
    stock = np.zeros_like(mesh.stock)
    stock[list(active)] = 1
    for u in sources:
        stock[u] += 1
    stock[center] += 3 + local
    b = Settlement(replace(mesh, stock=stock, hand=opening))
    b.stock[center] -= 3  # Unspent lab budget for the comparison job.
    view = View(*(getattr(b, k).ctypes.data for k in FIELDS))
    idx = {u: i for i, u in enumerate(sites)}

    def pay(u):
        actions = np.array([u], dtype=np.int32)
        return native().mounted(
            ct.byref(view),
            mesh.sink,
            mesh.bea,
            b.front.shape[1],
            actions.ctypes.data,
            1,
        )

    def words(cuts=None):
        records = []
        for u in np.flatnonzero(b.credit + b.debit):
            tape = b.words(u)
            if cuts is not None:
                tape = tape[cuts[u] :]
            if len(tape):
                records.append([idx[int(u)], tape.tobytes().hex()])
        return records

    # Only the grant currently propagated on this arm is released. Every
    # intermediate resident follows its native door; no routing choice is made.
    for source in sources:
        u = source
        while u in active and u != center:
            assert pay(u) == 0
            u = int(mesh.near[u, int(b.words(u)[-1])])
            assert u != mesh.sink
    cuts = b.credit + b.debit
    travel = words()
    hits = int(b.credit[center])
    hands = b.hand.copy()
    bids = []
    for _ in range(3):
        answer = pay(center)
        assert answer in (0, 8)
        bids.append(answer)
        if answer == 8:
            actions = np.array([-(center + 1), 1, center], dtype=np.int32)
            assert (
                native().mounted(
                    ct.byref(view),
                    mesh.sink,
                    mesh.bea,
                    b.front.shape[1],
                    actions.ctypes.data,
                    3,
                )
                == 0
            )
    assert pay(center) == 8 and np.array_equal(hands, b.hand)
    return [travel, bids, words(cuts)], hands, hits


def acquire(level):
    with gzip.open(GUIDE / f"level{level}.json.gz") as f:
        d = json.load(f)
    mesh = BASE["prepare"](level, placement=1)
    mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
    sites = d["sites"]
    strip = sites[:31]
    original = np.zeros_like(mesh.hand)
    original[sites] = d["hands"]
    pool = {}
    settings = {}

    def book(raw):
        s = json.dumps(raw, separators=(",", ":"))
        return pool.setdefault(s, len(pool))

    for r, spacing in product((3, 4, 6), repeat=2):
        left, right = strip[15 - r], strip[15 + r]
        pockets = [sites[d["sides"][i][0]] for i in (15 - spacing, 15 + spacing)]
        active = set(strip + pockets)
        hands = original.copy()
        shots = []
        # Save each side's first center-paying opening for a prospective joint
        # purchase using only that side's qualified, paid preparation history.
        pilots = [None, None]
        for shot in range(N):
            start = hands
            raw, hands, _ = measure(mesh, sites, start, active, [left, right])
            shots.append(book(raw))
            receiver = bytes.fromhex(dict(raw[0]).get(15, ""))
            donors = {d["chart"][15][1][a - 3] for a in receiver}
            for arm, neighbor in enumerate((14, 16)):
                if pilots[arm] is None and neighbor in donors:
                    pilots[arm] = shot, start
        assert all(p is not None for p in pilots)
        # Half-guides do not touch until the center. Set their measured ready
        # doors from the two independent calibrations; use the original center.
        enrolled = original.copy()
        for arm, half in enumerate(
            (strip[:15] + pockets[:1], strip[16:] + pockets[1:])
        ):
            enrolled[half] = pilots[arm][1][half]
        controls = {}
        for name, sources, local in (
            ("blank", [], 0),
            ("left", [left], 0),
            ("right", [right], 0),
            ("both", [left, right], 0),
            ("reverse", [right, left], 0),
            ("local_two", [], 2),
            ("local_three", [], 3),
        ):
            raw, _, _ = measure(mesh, sites, enrolled, active, sources, local)
            controls[name] = book(raw)
        settings[f"{spacing}/{r}"] = dict(
            shots=shots, pilots=[p[0] for p in pilots], controls=controls
        )
    return dict(
        level=level, N=N, records=[json.loads(s) for s in pool], settings=settings
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for level in (3, 202):
        dst = HERE / f"level{level}.json.gz"
        raw = json.dumps(acquire(level), sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] and not dst.exists():
            with dst.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(dst.read_bytes())
        print("Verified", level, flush=True)
