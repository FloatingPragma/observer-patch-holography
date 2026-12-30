"""Generate repeated pulses only from actual local receipts of the previous pulse."""

import argparse
from collections import deque
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PULSE = run_path(str(HERE.parent / "acquire.py"))
N, LIVE, CLOCK = (PULSE[k] for k in ("N", "LIVE", "CLOCK"))


def route(chart, u, v):
    paths = {u: (u,)}
    todo = deque([u])
    while v not in paths:
        a = todo.popleft()
        for b in sorted(chart[a][0]):
            if b in chart and b not in paths:
                paths[b] = paths[a] + (b,)
                todo.append(b)
    return paths[v]


def expose(cut, chart, path, mode, *, common_funding=None, count=33):
    caller, mirror = path[0], path[-1]
    assert caller != mirror and len(set(path)) == len(path)
    limit = count * (len(path) - 1 + (mode == "wait")) + 3
    meters = [v for v in chart[caller][1] if v in chart]
    supply = {h: 3 * (limit + 2) for h in set(path) | set(meters)}
    if common_funding is not None:
        supply = common_funding
    run = N["reserve"](cut, supply)
    N["advance_reserved"](run, supply, limit=0)
    plain = N["reserve"](cut, supply)
    N["advance_reserved"](plain, supply, limit=0)
    watched = set(path) | {v for h in path for v in chart[h][0] if v in chart}
    old = {h: int(cut.credit[h] + cut.debit[h]) for h in path}
    request = {b: 3 + chart[b][1].index(a) for a, b in pairwise(path)}
    response = {a: 3 + chart[a][1].index(b) for a, b in pairwise(path)}
    ticks = accepted = returns = waiting = 0
    ready = {caller: 1}
    # The mark is an instrument. Each relay listens only to its registered
    # door. All payment amounts, issue orders and recipient books are native.
    while ticks < limit and returns < count:
        run.mask[:] &= 28
        for h, flag in ready.items():
            run.mask[h] |= flag
        assert not run.settled
        run.advance(limit=1)
        plain.advance(limit=1)
        for h in path:
            page = run.words(h)
            fresh = page[old[h] :]
            old[h] = len(page)
            if any(b % 8 < 3 for b in fresh):
                ready.pop(h, None)
                if h == mirror and waiting:
                    ready[h] = 2
                    waiting = 0
            for word in fresh:
                b = int(word)
                if h == caller and b % 8 == response[h]:
                    ticks += 1
                if b % 8 == request.get(h) and b & 8:
                    if h == mirror:
                        accepted += 1
                        if mode == "break" and accepted == 4:
                            continue
                        if mode == "wait":
                            waiting = 1
                        else:
                            ready[h] = 2
                    else:
                        ready[h] = ready.get(h, 0) | 1
                if b % 8 == response.get(h) and b & 16:
                    if h == caller:
                        returns += 1
                        ready[h] = 1
                    else:
                        ready[h] = ready.get(h, 0) | 2
    marked = LIVE["pages"](cut, run, watched)
    baseline = LIVE["pages"](cut, plain, watched)
    strip = bytes(i & 231 for i in range(256))
    assert set(marked) == set(baseline)
    assert all(
        bytes.fromhex(t).translate(strip) == bytes.fromhex(baseline[h]).translate(strip)
        for h, t in marked.items()
    )
    return dict(
        path=path,
        mode=mode,
        words=marked,
        opening={str(h): int(cut.credit[h]) for h in path},
        fund=supply,
    )


def run():
    chart, _, _, states = CLOCK["specimens"](2)
    out = {}
    for name in ("blank", "direct"):
        bank = states[name][2]
        cases = []
        for h in (283, 440, 258):
            path = route(chart, 276, h)
            for track in (path, path[::-1]):
                for mode in ("on", "wait", "break"):
                    cases.append(expose(bank, chart, track, mode))
        out[name] = cases
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    CLOCK["LAB"]["archive"](HERE / "series.json.gz", run(), opts.record)
    print("Replayed 36 clocked echo series on Level 2")
