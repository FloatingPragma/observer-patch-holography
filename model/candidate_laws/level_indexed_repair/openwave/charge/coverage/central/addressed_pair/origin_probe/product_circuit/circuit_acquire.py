"""Compare physically paid oriented circuits through the same two isolated products."""

from collections import Counter
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys
import gzip
import json
import numpy as np

HERE = Path(__file__).resolve().parent
LOOP = (33358343, 33358338, 33363973, 33363974, 33363969, 33358336)
C0, C1 = LOOP[0], LOOP[3]


def measure(s, mesh, ids, stock, hands, order, live, direction, mount, fresh):
    sim, native = s["S"], s["SERVICE"]
    src = s["SOURCE"]
    children = s["CHILD"]
    catch = (C0, C1)
    base = sim.Settlement(replace(mesh, stock=stock, hand=hands)).advance()
    assert base.settled and not native["counts"](base).any()
    bank = sim.reserve(base, Counter({ids[u]: 15 for u in LOOP} | {ids[src]: 17}))
    words = []
    grants = []
    parked = []

    def grant(u):
        sim.advance_reserved(bank, [ids[u]], limit=0)
        grants.append((len(words), u))

    def pay(u, bid=False):
        if int(bank.stock[ids[u]]) < 2:
            assert bid
            # A local refusal is recorded at the same cut; buy only the deficit.
            before = native["counts"](bank)
            native["mounted"](bank, [ids[u]])
            assert not native["delta"](bank, before) and int(bank.stock[ids[u]]) < 2
            while int(bank.stock[ids[u]]) < 2:
                grant(u)
        before = native["counts"](bank)
        assert native["mounted"](bank, [ids[u]]) == 0
        step = native["delta"](bank, before)
        side = bytes.fromhex(step[str(u)])
        assert len(side) == 1 and side[0] < 3
        v = sim.chart(u)[side[0]]
        words.append((u, v, step))
        return v

    grant(src)
    grant(src)
    assert [pay(src), pay(src)] == list(children)
    positions = list(children)
    for i in order:
        while positions[i] in s["RING"]:
            positions[i] = pay(positions[i])
            assert positions[0] != positions[1]
        c = positions[i]
        assert c in catch and bank.stock[ids[c]] == 1
        if fresh or c not in live:
            # Isolate this paid delivery at the instant of its catch.
            bank.stock[ids[c]] -= 1
            bank.stock[mesh.sink] += 1
            parked.append((len(words), c))
    if fresh:
        for u in live:
            grant(u)
    cuts = [len(words)]
    grant_cuts = [len(grants)]
    if direction:
        for i in range(6):
            u = LOOP[direction * i % 6]
            v = LOOP[direction * (i + 1) % 6]
            for attempt in range(3):
                if pay(u, True) == v:
                    break
            else:
                raise AssertionError("missed a door during a full turn")
    if direction == -1 and mount in ("matched", "extra"):
        for u, n in zip(LOOP, (0, 0, 1, 2, 2, 1), strict=True):
            for _ in range(3 * n):
                pay(u, True)
    if direction and mount == "extra":
        for u in LOOP:
            for _ in range(3):
                pay(u, True)
    cuts.append(len(words))
    grant_cuts.append(len(grants))
    # The two catchers are nonadjacent; neither buyer can reply to the other.
    # All nonbuyer stations stay held during each assay.
    bids = {}
    for u in catch:
        initial = bank.stock[ids[u]]
        buyers = []
        for _ in range(3):
            cost = len(grants)
            receiver = pay(u, True)
            buyers.append((receiver, len(grants) - cost))
        assert sum(v for _, v in buyers) == max(0, 4 - int(initial))
        bids[u] = buyers
    return dict(
        fresh=fresh,
        order=order,
        arrivals=positions,
        retained=list(live),
        parked=parked,
        grant_cuts=grant_cuts,
        grants=grants,
        cuts=cuts,
        bids=bids,
        words=words,
    )


def acquire(s, width):
    mesh, ids, stock = s["MOUNT"]["apparatus"](width)
    # All pending auxiliary stock remains outside the science route.
    hands = np.zeros_like(mesh.hand)
    for u, k in zip(s["RING"], s["OPENING"], strict=True):
        hands[ids[u]] = k
    for i, u in enumerate((C0, C1), 1):
        hands[ids[u]] = s["S"].chart(u).index(s["RING"][i])
    for u in (LOOP[1], LOOP[2]):
        assert stock[ids[u]] == 0
        stock[ids[u]] = 1
    assert all(LOOP[(i + 1) % 6] in s["S"].chart(u) for i, u in enumerate(LOOP))
    trials = {}
    for mount in ("home", "balanced", "matched", "extra"):
        for i in (1, 2):
            u = LOOP[i]
            hands[ids[u]] = s["S"].chart(u).index(LOOP[i + 1]) if mount != "home" else 0
        for priority in (0, 1):
            prio = mesh.priority
            if priority:
                prio = np.sort(mesh.near, axis=1)
                prio[prio == mesh.sink] = -1
            base = replace(mesh, priority=prio)
            for order in ((0, 1), (1, 0)):
                for mask in range(4):
                    live = [u for i, u in enumerate((C0, C1)) if mask & (1 << i)]
                    for d in (-1, 0, 1):
                        for fresh in (0, 1) if mount == "matched" else (0,):
                            key = f"{mount}/{priority}/{order[0]}/{mask}/{d}/{fresh}"
                            trials[key] = measure(
                                s, base, ids, stock, hands, order, live, d, mount, fresh
                            )
    homes = {u for row in trials.values() for a, b, _ in row["words"] for u in (a, b)}
    return {
        "drains": sorted(
            {v for u in homes for v in s["S"].chart(u) if s["S"].drain(v // 2)}
        ),
        "chart": {u: list(s["S"].chart(u)) for u in homes},
        "trials": trials,
    }


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--record"]
    if not __debug__ or len(args) > 1:
        raise SystemExit("Use assertions; optionally pass the origin_probe directory.")
    source = Path(args[0]).resolve() if args else HERE.parent
    s = run_path(str(source / "acquire.py"))
    rows = acquire(s, 3)
    assert rows == acquire(s, 6)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "circuit_books.json.gz"
    if "--record" in sys.argv:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(file.read_bytes())
    print("240 paired-product circuit exposures per collar reproduced.")
