"""Acquire unsteered, single-grant images and a separate source-off work ruler."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
MOTION = run_path(str(HERE.parent / "source_motion/read.py"))
MOUNT = run_path(str(MOTION["SOURCE"] / "acquire.py"))["mount"]


def capture(width, transparent=False):
    training = MOTION["load"](MOTION["HERE"] / "books.json.gz")[str(width)]
    sources = training["sources"]
    arms = iter(("C3", "blank", "direct"))
    skip = (
        set(map(int, training["arms"]["C3"]["shots"]))
        | set(map(int, training["arms"]["C3"]["formation"]))
        | set(sources)
    )
    all_known = {int(u) for u in training["roster"]}

    def named(short):
        (u,) = [v for v in all_known if v % 1000000 == short]
        return u

    forks = {
        named(788058): (named(788063), named(788053)),
        named(788051): (named(788054), named(788060)),
    }

    def expose(opening, pairs, loc, register, words, clock, bids):
        from continuation import advance_reserved, reserve

        arm = next(arms)
        reach = set(forks)
        front = set(forks)
        for _ in range(5):
            front = {
                v for u in front for v in register(u)["doors"] if v is not None
            } - reach
            reach |= front
        loading = {}
        if transparent:
            vacant = []
            for u in sorted(reach - skip):
                shots = []
                for n in (1, 2):
                    bank = reserve(opening, {loc(u): n})
                    advance_reserved(bank, {loc(u): n}, limit=0)
                    while (
                        not bank.settled and clock(bank, u)[1] == clock(opening, u)[1]
                    ):
                        bank.advance(limit=1)
                    shots.append(words(opening, bank))
                    if shots[-1]:
                        break
                assert shots[-1]
                loading[str(u)] = shots
                if len(shots) == 2:
                    vacant.append(loc(u))
            loaded = reserve(opening, vacant)
            advance_reserved(loaded, vacant)
            assert not words(opening, loaded) and bids(loaded) == bids(opening)
            opening = loaded
        rays = {}
        gates = {}
        bids_at_fork = {}
        for y in forks:
            bank = reserve(opening, [loc(y)])
            advance_reserved(bank, [loc(y)], limit=0)
            while clock(bank, y)[1] == clock(opening, y)[1] and not bank.settled:
                bank.advance(limit=1)
            bids_at_fork[str(y)] = words(opening, bank)
        for h in sorted(reach - skip):
            k = loc(h)
            shot = reserve(opening, [k])
            advance_reserved(shot, [k])
            raw = words(opening, shot)
            rays[str(h)] = raw
            if not raw:
                continue
            chart = {u: register(int(u)) for u in raw}
            loss = int(
                shot.debit.sum()
                - opening.debit.sum()
                - shot.credit.sum()
                + opening.credit.sum()
            )
            path = MOTION["flight"](h, raw, chart, loss)
            for y, pixels in forks.items():
                stop = set((*pixels, *sources, y))
                first = next((j for j, u in enumerate(path) if u in stop), None)
                if (
                    first is None
                    or path[first] != y
                    or first + 1 >= len(path)
                    or path[first + 1] not in pixels
                ):
                    continue
                # Reacquire to the actual receiver's first credited science arrival.
                target = path[first + 1]
                copy = reserve(opening, [k])
                advance_reserved(copy, [k], limit=0)
                while clock(copy, target)[0] == clock(opening, target)[0]:
                    assert not copy.settled
                    copy.advance(limit=1)
                gates[f"{h}/{y}"] = {"words": words(opening, copy), "bids": bids(copy)}
        result = {"rays": rays, "bids_at_fork": bids_at_fork, "detections": gates}
        if transparent:
            result["loading_offers"] = loading
            result["loaded_bids"] = bids(opening)
        if arm == "blank":
            buyers = sorted(
                set(sources[1:]) | set(forks) | {v for p in forks.values() for v in p}
            )
            watched = sorted(
                set(buyers)
                | {v for u in buyers for v in register(u)["doors"] if v is not None}
            )
            cols = {}
            for n in (48, 96, 192):
                part = {}
                for u in buyers:
                    bank = reserve(opening, {loc(u): n})
                    advance_reserved(bank, {loc(u): n})
                    # Keep the complete column, including payments outside the aperture.
                    part[str(u)] = words(opening, bank)
                cols[str(n)] = part
            result["survey"] = {
                "buyers": buyers,
                "local": {
                    str(h): [int(opening.hand[loc(h)]), *clock(opening, h)]
                    for h in watched
                },
                "columns": cols,
            }
        return result

    return MOUNT(width, continuation=expose, pending_at_20=False)


if __name__ == "__main__":
    if not __debug__ or not set(sys.argv[1:]) <= {"--record", "--transparent"}:
        raise SystemExit("Enable assertions.")
    transparent = "--transparent" in sys.argv
    payload = {str(w): capture(w, transparent) for w in (14, 18)}
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("transparent.json.gz" if transparent else "books.json.gz")
    if "--record" in sys.argv:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both held image acquisitions and all six independent survey panels replayed."
    )
