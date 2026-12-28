"""Take native books beyond the six-shutter aperture's common link."""

from dataclasses import replace
from functools import cache
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire import ARMS, RING, SHUTTERS, SOURCE, collector
from sphere202 import Settlement, distances, front_opening, peers


@cache
def reference():
    end, last, clock, routes = collector()
    excluded = set(routes) | set(RING + ARMS + SHUTTERS) | {end}
    pool = {2 * h + i for h in distances(14) for i in (0, 1)} - excluded

    def extend(walk):
        if len(walk) == 25:
            return walk
        for u in peers(walk[-1]):
            if u in pool and u not in walk:
                result = extend((*walk, u))
                if result is not None:
                    return result
        return None

    path = extend((end, clock))
    assert path is not None
    return path


def flight(radius, sector, turn, mode, setting, mark=0, emit=True, tick=True):
    end, last, gate, routes = collector()
    other = next(u for u in peers(end) if u not in (last, gate))
    outlets = tuple(u for u in peers(gate) if u != end)
    assert other == 1601 and outlets == (162, 164)
    mesh, loc = front_opening(radius)
    stocks, hands, mask = mesh.stock.copy(), mesh.hand.copy(), mesh.mask.copy()
    stocks[loc(SOURCE)] += int(emit)
    mask[loc(SOURCE)] = mark

    def aim(u, v):
        hands[loc(u)] = peers(u).index(v)

    for u, v in routes.items():
        aim(u, v)
    for j, u in enumerate(RING):
        aim(u, ARMS[j] if j == sector else RING[(j + turn) % 6])
        aim(ARMS[j], SHUTTERS[j])
    aim(SOURCE, RING[0])
    if mode == "fresh":
        aim(end, gate)
        aim(gate, outlets[setting])
        for u in outlets:
            stocks[loc(u)] = 0
        assert not (set(outlets) | {gate}) & set(routes)
    elif mode == "echo":
        aim(end, other)
    else:
        assert mode == "clock"
        stocks[loc(end)] = 0
        line = reference()[: setting + 1][::-1]
        assert line[0] % 2 == SOURCE % 2 and line[-2:] == (gate, end)
        stocks[loc(line[0])] += int(tick)
        for u, v in zip(line, line[1:]):
            aim(u, v)
    bank = Settlement(replace(mesh, stock=stocks, hand=hands, mask=mask))
    if mode == "fresh":
        bank.advance()
        assert bank.settled
    elif mode == "clock":
        while bank.credit[loc(end)] < int(emit) + int(tick):
            assert bank.progress[0] < 64 and not bank.settled
            bank.advance(limit=1)
    else:
        while not bank.credit[loc(end)]:
            assert bank.progress[0] < 40 and not bank.settled
            bank.advance(limit=1)
        before = int(bank.debit[loc(other)])
        while bank.debit[loc(other)] == before:
            assert bank.progress[0] < 43 and not bank.settled
            bank.advance(limit=1)
    assert not bank.page.any() and not bank.known.any()
    words = {}
    for i, h in enumerate(mesh.names):
        for lane in (0, 1):
            u = 2 * i + lane
            if bank.debit[u] or bank.credit[u]:
                words[str(2 * h + lane)] = bank.words(u).tobytes().hex()
    return words


def record():
    cases = {}
    for sector in range(6):
        for turn in (-1, 1):
            menu = [("echo", 0, 0, True, False)]
            menu += [("fresh", i, m, True, False) for i in (0, 1) for m in (0, 1)]
            menu += [("clock", d, 0, True, True) for d in (18, 24)]
            for mode, setting, mark, emit, tick in menu:
                key = f"{mode}/{sector}/{turn}/{setting}/{mark}"
                args = sector, turn, mode, setting, mark, emit, tick
                cases[key] = flight(15, *args)
                assert cases[key] == flight(16, *args)
    for d in (18, 24):
        for emit, tick in ((True, False), (False, True)):
            args = 0, 1, "clock", d, 0, emit, tick
            key = f"calibrate-clock/{d}/{int(emit)}"
            cases[key] = flight(15, *args)
            assert cases[key] == flight(16, *args)
    sites = {int(u) for books in cases.values() for u in books}
    return dict(
        cases=cases, rosters={u: peers(u) for u in sorted(sites)}, reference=reference()
    )


if __name__ == "__main__":
    data = json.dumps(record(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if "--record" in sys.argv:
        target.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert data == gzip.decompress(target.read_bytes())
    print("88 exposures matched across both physical Level 202 collars.")
