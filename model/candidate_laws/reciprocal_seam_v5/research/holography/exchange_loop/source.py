"""Close the past of the release stations and all exits on the Level 202 registration."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json

from ....openwave.row_04 import field_extra
from ....openwave.world import lens_archive as archive

PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
LENS = "3a9e3ea28adbb6106f6dcfe97fc8b82ec96a59e75db1bf72498cdff6cf8a9f4c"
HOMES = (785, 1106, 796, 787)
WALLS = (784, 790, 799, 1107, 1118)
PILOT = (178184, 396623, 1218303)
START = 2**21 + 1
ATTEMPTS = 2**18
SEED = 2026120202
FORK = (790, 796, 785, 1106, 1118, 787)
BARRIERS = (784, 799, 1107, 1113, 1119)
FORK_START = START + ATTEMPTS
FORK_TRIALS = 2**21
MATCHED = 8192


def registration(fork=False):
    homes, walls = (FORK, BARRIERS) if fork else (HOMES, WALLS)
    rows = field_extra.registration()
    if archive.stream.PIN != PIN or sha256(archive.DATA.read_bytes()).hexdigest() != LENS:
        raise ValueError("Check central records")
    edges = set()

    def visit(h, cutoff=None):
        for other, t in archive.links(rows[h]).items():
            if not t or (cutoff is not None and t >= cutoff):
                continue
            edge = t, min(h, other), max(h, other)
            if edge in edges:
                continue
            if archive.links(rows[other]).get(h) != t:
                raise ValueError("Opposite offer missing")
            edges.add(edge)
            visit(h, t)
            visit(other, t)

    for h in homes + walls:
        visit(h)
    ordered = sorted(edges)
    exits = {y for _, i, j in ordered for x, y in ((i, j), (j, i)) if x in homes} - set(homes)
    inside = [i for i, (_, x, y) in enumerate(ordered) if x in homes and y in homes]
    topology = [(785, k) for k in HOMES[1:]]
    if fork:
        topology.extend([(1106, 1118), (790, 796)])
    if exits != set(walls) or [ordered[i][1:] for i in inside] != topology:
        raise ValueError("Different survey")
    names = sorted({h for _, x, y in ordered for h in (x, y)})
    return dict(manifest=PIN, seed=SEED, pilot=() if fork else PILOT,
                start=FORK_START if fork else START, attempts=FORK_TRIALS if fork else ATTEMPTS,
                matched=MATCHED if fork else 0,
                keys=[archive.BASE + h for h in names],
                initial=[bytes.fromhex(rows[h][3])[0] for h in names],
                homes=[names.index(h) for h in homes], walls=[names.index(h) for h in walls],
                pairs=[[names.index(i), names.index(j)] for _, i, j in ordered], inside=inside)


def sources(data):
    """Track initial singles by address, new singles by label and the link endpoints."""
    initial = [key if n == 1 else n * 3 for key, n in zip(data["keys"], data["initial"], strict=True)]
    last = {i: k for k, pair in enumerate(data["pairs"]) for i in pair}
    required = {i: 1 for i in data["homes"]} | {i: 2 for i in data["walls"]}

    def size(stock):
        return 0 if stock == 0 else 2 if stock == 6 else 1

    live = {((), ()): 1}
    for k, (i, j) in enumerate(data["pairs"]):
        fresh = Counter()
        for (state, links), weight in live.items():
            previous = dict(state)
            a, b = previous.pop(i, initial[i]), previous.pop(j, initial[j])
            delta = abs(size(a) - size(b))
            pairs = (((a, b), (a, b)), ((a, b), (b, a)), ((4, 5), (5, 4)))[delta]
            for u, v in pairs:
                arm = previous.copy()
                for x, stock in ((i, u), (j, v)):
                    if k == last[x] and size(stock) != required.get(x, size(stock)):
                        break
                    if k < last[x] or x in data["homes"]:
                        arm[x] = stock
                else:
                    jumps = links + ((a, u),) if k in data["inside"] else links
                    fresh[tuple(sorted(arm.items())), jumps] += weight
        live = fresh
    for (state, links), weight in live.items():
        stocks = tuple(dict(state)[i] for i in data["homes"])
        yield stocks, links, Fraction(weight, 2 ** len(data["pairs"]))


def load_patterns(data):
    """All accepting patterns of addressed odd-total answers. A dot consumes no bit."""
    pairs = data["pairs"]
    last = {i: k for k, pair in enumerate(pairs) for i in pair}
    guard = {i: 1 for i in data["homes"]} | {i: 2 for i in data["walls"]}

    def extend(loads, pattern):
        k = len(pattern)
        if k == len(pairs):
            yield pattern
            return
        i, j = pairs[k]
        total = loads[i] + loads[j]
        for answer in ("01" if total % 2 else "."):
            values = loads.copy()
            values[i] = total // 2 + (answer == "1")
            values[j] = total - values[i]
            if all(x not in guard or last[x] > k or values[x] == guard[x] for x in (i, j)):
                yield from extend(values, pattern + answer)

    yield from extend(data["initial"], "")


def admitted(data):
    """Independently replay every load guard, testing common required bits first."""
    from ....sharp import digest

    patterns = list(load_patterns(data))
    keys, seed = data["keys"], data["seed"]
    links = [(keys[i], keys[j]) for i, j in data["pairs"]]
    if not all(i < j for i, j in links):
        raise ValueError("Check draw orientations")
    fixed = [(k, int(col[0])) for k, col in enumerate(zip(*patterns, strict=True))
             if len(set(col)) == 1 and col[0] != "."]
    for shot in range(data["start"], data["start"] + data["attempts"]):
        def bit(k):
            return digest(b"reciprocal-seam-v5-odd", seed, shot, *links[k])[0] & 1

        if all(bit(k) == b for k, b in fixed):
            if any(all(c == "." or bit(k) == int(c) for k, c in enumerate(p)) for p in patterns):
                yield shot


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fork", action="store_true")
    print(json.dumps(registration(parser.parse_args().fork)))
