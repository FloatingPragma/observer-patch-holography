"""Mount a capacity test on a stock-four neighbourhood without turning the sources."""

from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
live = run_path(str(HERE / "paired_window.py"))
lab = run_path(str(HERE / "paired_stock.py"))
near, q, eligible = lab["near"], lab["q"], lab["inside"]
seeds = (*live["seeds"], 83603)
FILE = HERE / "reserve.json.gz"
SECOND = HERE / "reserve_outside.json.gz"
held = (83604, 83605)


def design():
    matched, guards = {}, {}
    for u in eligible:
        # The door just before u must be the one exterior door.
        v = next(v for v in near(u) if near(v)[near(v).index(u) - 1] not in q)
        assert v not in matched
        matched[v] = u
        other, outside = (near(v)[(near(v).index(u) + j) % 3] for j in (1, 2))
        assert other in q and outside not in q
        guards.setdefault(outside, set()).add(v)
    turns = {}
    for w, relays in guards.items():
        turns[w] = next(k for k in range(3)
                        if relays <= {near(w)[k], near(w)[(k + 1) % 3]})
    return matched, turns


def menu(mounted):
    if mounted:
        return [(0, 0), *permutations(eligible, 2)]
    return live["moves"] + list(live["alternatives"].items())


def witnesses():
    matched, guards = design()
    outside = {}
    for w in guards:
        contacts = set(near(w)) & matched.keys()
        if len(contacts) == 1 and all(not live["grid"]["drains"](202, s)
                                      for t in near(w) for s in near(t)):
            outside[w], = contacts
    return outside


def challenges():
    return [(0, 0), *((next(u for u in eligible if u != v), v) for v in eligible)]


def observe(seed, radius, reverse, dist, outside):
    from engine import Settlement

    prepare = run_path(str(live["LAB"] / "gap_cones.py"))["prepare_region"]
    opening, ix = prepare(seed, radius, dist)
    base = opening.a
    del opening
    ids = {2 * h + b: 2 * i + b for h, i in ix.items() for b in (0, 1)}
    matched, guards = design()
    rows = {}
    settled = sha256()
    panel = sorted(lab["sites"] | witnesses().keys()) if outside else sorted(lab["sites"])
    for mounted in ((True,) if outside else (False, True)):
        stock, hand = base.stock.copy(), base.hand.copy()
        if mounted:
            for v, u in matched.items():
                stock[ids[v]] = 0
                hand[ids[v]] = (near(v).index(u) + 1) % 3
            for w, k in guards.items():
                hand[ids[w]] = k
        for u, v in (challenges() if outside else menu(mounted)):
            start = stock.copy()
            if u:
                start[ids[u]] -= 1
                start[ids[v]] += 1
            trial = Settlement(replace(base, stock=start, hand=hand))
            trial.advance(limit=5, reverse=reverse)
            assert not trial.settled
            key = f"{int(mounted)}/{u}/{v}"
            rows[key] = [trial.words(ids[s]).tobytes().hex() for s in panel]
            trial.advance(reverse=reverse)
            assert trial.settled
            settled.update(trial.fingerprint().encode())
    print(seed, radius, len(rows), settled.hexdigest()[:16], flush=True)
    return rows, settled.hexdigest()


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--outside"}:
        raise SystemExit("Enable assertions. Use --record to create the missing archive.")
    sys.path.insert(0, str(HERE.parents[3]))
    outside = "--outside" in sys.argv
    path = SECOND if outside else FILE
    distance = live["certify"]((21, 26), 5)
    assert 5 + max(distance[w // 2] for w in witnesses()) < 21
    results = {}
    for seed in held if outside else seeds:
        data, inner = observe(seed, 21, False, distance, outside)
        other, outer = observe(seed, 26, True, distance, outside)
        assert data == other
        results[seed] = dict(traces=data, inner=inner, outer=outer)
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(raw), path.stat().st_size, sha256(raw).hexdigest())
