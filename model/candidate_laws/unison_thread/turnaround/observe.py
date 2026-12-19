"""Use only the sender's incoming words and active appointments for each route."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from ...chime import memory, sphere
from ..natural_return import read as natural
from . import prepare


def routes(info, lab):
    n = len(info["neighbors"])
    cols = memory.chart(info)[2]
    addresses = [
        dict(zip(ns, map(int, ids), strict=True))
        for ns, ids in zip(info["neighbors"], cols, strict=True)
    ]
    words = sphere._codes(info).reshape(n, -1, 3)
    if "seed" in info or n != 80 or len(lab) != info["passes"]:
        raise ValueError("not a full controlled delivery")
    rows = []
    occupied = set()
    for a, load in enumerate(info["initial_loads"]):
        if load != 2:
            continue
        trip = natural.follow(a, 1, words, lab, addresses)
        if not trip or trip["j"] != a or trip["ambiguous"] or trip["cancel"][2] != a:
            raise ValueError("unmatched release")
        moves = []
        for t, e, i, j, _, _, c, _ in trip["events"]:
            if c // 27 != c // 3 % 3 and c // 27 + c // 9 % 3 == 3:
                moves.append((t, i, j))
        if len(moves) != 4:
            raise ValueError("unexpected crossing count")
        d, r, s, u = (m[0] for m in moves)
        m, b = moves[0][-1], moves[1][-1]
        if (
            not 2 < d < r < s < u < trip["t"]
            or s - r < 2
            or moves != [(d, a, m), (r, m, b), (s, b, m), (u, m, a)]
            or a in info["neighbors"][b]
            or a == b
        ):
            raise ValueError("wrong trip")
        if not occupied.isdisjoint([a, m, b]) or any(
            x in occupied for z in (a, m, b) for x in info["neighbors"][z]
        ):
            raise ValueError("coupled tags")
        occupied.update([a, m, b])
        dwell = list(range(r + 1, s))
        launch, reply = [], []
        for t, e, i, j, *_ in trip["events"]:
            if t == 2:
                if i != a:
                    raise ValueError("launch")
                launch.append([t, e])
            if t in dwell:
                if i != b or j == a:
                    raise ValueError("dwell contact")
                reply.append([t, e])
        if len(launch) != 3 or len(reply) != 3 * len(dwell):
            raise ValueError("incomplete marker")
        rows.append(
            dict(
                **trip,
                launch=launch,
                reply=reply,
                dwell=dwell,
                b=b,
                departure=d,
                arrival=r,
                send=s,
                back=u,
                elapsed=u - d,
                remote=s - r,
                net=u - d - (s - r),
                overhead=trip["t"] - u,
            )
        )
    if len(rows) != 8:
        raise ValueError("incomplete paths")
    return rows


def receipts(job):
    root, seed = job
    # Verify every sender and remote station, not just the shared copies.
    first = prepare.read(seed, root)[0]
    rows = routes(first[0], first[1]["lab"])
    homes = sorted(set(h for r in rows for h in [r["j"], r["b"]]) - {0, 79})
    copies = prepare.read(seed, root, homes)
    sealed = {view[-1]["receiver"]: view[-1] for view in copies}
    if sorted(sealed) != sorted([0, 79, *homes]):
        raise ValueError("missing copy")
    return [sealed[h] for h in sorted(sealed)]


def report(root=prepare.ROOT):
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows = pool.map(receipts, [(root, seed) for seed in prepare.STARTS])
        return dict(
            manifest=prepare.digest(root / "manifest.json"),
            copies={
                prepare.key(s): r for s, r in zip(prepare.STARTS, rows, strict=True)
            },
        )


if __name__ == "__main__":
    import sys

    print(
        json.dumps(
            report(Path(sys.argv[1]) if len(sys.argv) > 1 else prepare.ROOT), indent=1
        )
    )
