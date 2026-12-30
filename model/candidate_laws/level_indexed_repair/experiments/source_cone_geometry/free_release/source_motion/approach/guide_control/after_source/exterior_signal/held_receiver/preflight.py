"""Commission the initial door, cost and distance surveys without launching a through ray."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "acquire.py"))
BASE = PREVIOUS["BASE"]
PAY = PREVIOUS["PAY"]
RET = PREVIOUS["RET"]
LOAD = BASE["load"]
EMITTERS = (8, 97, 15)
TARGET = 788054


def measure(width):
    from continuation import reserve, advance_reserved

    def expose(start, ring, loc, reg, words, clock, bids):
        c = ring[0]

        def quote(cut, h):
            for n in range(3):
                grant = {loc(h): n}
                shot = reserve(cut, grant)
                advance_reserved(shot, grant, limit=0)
                paid = PAY(shot, loc(h))
                receipt = words(cut, shot)
                if paid:
                    return [n, receipt]
                assert not receipt
            raise RuntimeError("station does not have a payable door")

        def port(tape, h):
            raw = bytes.fromhex(tape[str(h)])
            assert len(raw) == 1 and raw[0] % 8 < 3
            return raw[0] % 8

        first = ring[1]
        if reg(first)["doors"][port(quote(start, first)[1], first)] == c:
            return {}
        region = set(ring)
        for _ in range(6):
            region.update(
                j for h in tuple(region) for j in reg(h)["doors"] if j is not None
            )
        v = next(h for h in region if h % 1000000 == TARGET)
        fill = sorted(h for h in region if h not in (25, c) and not start.stock[loc(h)])
        silent = [loc(h) for h in fill]
        start2 = reserve(start, silent)
        advance_reserved(start2, silent)
        assert not words(start, start2)
        data = {}
        for arm in ("off", "on", "fill", "drop"):
            inactive = arm in ("off", "fill")
            cut = reserve(start2, [loc(c)] if arm == "fill" else [])
            if inactive:
                RET(cut, loc(c))
            shot = reserve(cut, [loc(c)])
            advance_reserved(shot, [loc(c)], limit=0)
            while not shot.settled and clock(shot, c)[0] == clock(cut, c)[0]:
                shot.advance(limit=1)
            RET(shot, loc(c))
            shot.advance()
            drive = words(cut, shot)
            if arm == "fill":
                advance_reserved(shot, [loc(c)])
            if arm == "drop":
                RET(shot, loc(c))
            offers = {}
            paths = {}
            for e in EMITTERS:
                visited = Counter()
                h = e
                route = [e]
                while True:
                    if str(h) not in offers:
                        offers[str(h)] = quote(shot, h)
                    n, bid = offers[str(h)]
                    if n == 2:
                        break
                    assert n == 1
                    idx = (port(bid, h) + visited[h]) % 3
                    visited[h] += 1
                    h = reg(h)["doors"][idx]
                    route.append(h)
                    if h in (None, v, 25, c) or len(route) == 61:
                        break
                paths[str(e)] = route
            # Buy a tetrahedron for each possible pair of sky doors. This also
            # permits scoring a wrong direction without choosing a new standard.
            members = [v, *reg(v)["incoming"], c]
            assert len(set(members)) == 5
            local = set(members).union(*(reg(h)["doors"] for h in members))

            def buy(h, n):
                grant = {} if h is None else {loc(h): n}
                trial = reserve(shot, grant)
                advance_reserved(trial, grant)
                return words(shot, trial)

            data[arm] = {
                "offers": offers,
                "paths": paths,
                "drive": drive,
                "bids": bids(shot),
                "local": {
                    str(h): [int(shot.hand[loc(h)]), *clock(shot, h)] for h in local
                },
                "members": members,
                "blank": buy(None, 0),
                "columns": {
                    str(n): {str(h): buy(h, n) for h in members} for n in (96, 192)
                },
            }
        return {"receiver": v, "fill": fill, "data": data}

    return BASE["capture"](width, False, prepared=expose)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    raw = json.dumps(
        {str(w): measure(w) for w in (14, 18)}, sort_keys=True, separators=(",", ":")
    ).encode()
    target = HERE / "preflight.json.gz"
    if "--record" in sys.argv:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Independent door and preflight work measurements reproduced.")
