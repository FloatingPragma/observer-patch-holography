"""Execute complete Janus Normals releases and score the two replies independently."""

from collections import Counter
from functools import partial
from hashlib import sha256
import json
from math import cos, fsum, log, pi, sin, sqrt
from multiprocessing import Pool
from pathlib import Path
from subprocess import run
import sys

from . import service
from .. import return_net
from ...janus import network
from ..readout import classify
from ...janus.split_reader.turn import gram, pair

S = 2/sqrt(5)
SWITCH = {(-1, -1): "once", (-1, 1): "forward", (1, -1): "reverse", (1, 1): "read"}
NAMED = {"8 to 0": [(8, 0)], "4 to 12": [(4, 12)]}
RELEASES = [(50200000, 4096), (50300000, 24576)]


def panels(level):
    near = network.levels()[level][0].across.tolist()
    groups = dict(NAMED) if level else {}
    used = set()
    for [(src, h)] in groups.values():
        assert return_net.route(near, h) == src
        used.update((src, h))
    other = []
    for h in range(len(near)):
        src = return_net.route(near, h)
        if src is not None and h not in used and src not in used:
            used.update((src, h))
            other.append((src, h))
    groups["others" if level else "small"] = other
    return groups


def independent(args, *, align=False):
    level, seed = args
    respond = partial(service.service, align=align)
    pages, books, _ = return_net.settle(level, seed, 1, seed % 3, service=respond)
    if books[0][-1] != books[-1][-1]:
        raise ValueError(f"Different endpoints at {seed}")
    book = [[[p.q, p.w, p.x, p.y] for p in books[0][-1][i][0]] for i in range(len(books))]
    return [seed, network.digest(pages, books), book]


def measure(book, sources, counts):
    for name, contacts in sources.items():
        for src, h in contacts:
            v = book[src][0]
            p, middle, final = book[h]
            mode = SWITCH[v[3], p[3]]
            for index, row in enumerate((middle, final)):
                counts[name, mode, index][classify((p, v, row))] += 1


def verified(root, pool, level, first, count, install, replay):
    with install(root) as script:
        for start in range(first, first+count, 1024):
            n = min(1024, first+count-start)
            checks = pool.imap(replay, ((level, seed) for seed in range(start, start+n)), 8)
            lines = run(["node", str(script), str(level), str(start), str(n)],
                        check=True, stdout=-1).stdout.splitlines()
            for line, check in zip(lines, checks, strict=True):
                observed = json.loads(line)
                if observed != check:
                    raise ValueError(f"Different Collider settlement at {check[0]}")
                yield line, observed[2]


def release(root, pool, level, first, count, *, align=False):
    selected = panels(level)
    digest = sha256()
    counts = {(key, mode, slot): Counter()
              for key in selected for mode in SWITCH.values() for slot in (0, 1)}
    install = partial(service.install, align=align)
    replay = partial(independent, align=align)
    for line, book in verified(root, pool, level, first, count, install, replay):
        digest.update(line+b"\n")
        measure(book, selected, counts)
    return dict(level=level, first=first, count=count, digest=digest.hexdigest(),
                panels={name: len(row) for name, row in selected.items()},
                rows=[[*key, [[*k, v] for k, v in sorted(group.items())]]
                      for key, group in counts.items()])


def target(mode, slot):
    if not slot and mode != "read":
        return 0., 0., 1/3
    turns = {"once": 1, "forward": 2, "reverse": 0, "read": 2}[mode] if slot else 1
    scale = 9 if slot and mode == "read" else 3
    return S*cos(turns*pi/5)/scale, S*sin(turns*pi/5)/scale, 1/(sqrt(5)*scale)


def estimate(mode, slot, rows):
    size = matches = misses = 0
    terms = [[], [], []]
    for i, j, k, direction, n in rows:
        if i not in (2, 4):
            continue
        # classify stores p cross v. The planned positive transverse axis is v cross p.
        x, y = pair(i, j, k, -direction)
        z = gram(j)
        if slot or mode == "read":
            z *= 1 if i == 2 else -1
        for items, value in zip(terms, (x/S, y/S, z), strict=True):
            items.append(n*value)
        size += n
        if slot and mode in ("reverse", "forward"):
            # Read the projection on the predicted native axis from the signed triple.
            c = gram(k) if mode == "reverse" else (
                gram(i)*gram(j) + x*cos(2*pi/5) + y*sin(2*pi/5))
            matches += n*(c > .99)
            misses += n*(c < -.99)
    return size, sqrt(2*log(3840)/size), tuple(fsum(t)/size for t in terms), matches, misses


def square(z, d):
    a, b = z[:2]
    def bounds(x):
        return max(0, abs(x)-d)**2, (abs(x)+d)**2
    lx, ux = bounds(a)
    ly, uy = bounds(b)
    cross = [2*x*y for x in (a-d, a+d) for y in (b-d, b+d)]
    return ((3*(lx-uy)/S, 3*(ux-ly)/S), (3*min(cross)/S, 3*max(cross)/S))


def records():
    return [json.loads(line) for line in Path(__file__).with_name("records.jsonl").read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        if not __debug__:
            raise RuntimeError("Run with assertions enabled")
        with Pool(6) as pool:
            for level, args in enumerate(RELEASES):
                print(json.dumps(release(sys.argv[1], pool, level, *args), separators=(",", ":")), flush=True)
    else:
        for result in records():
            for name, mode, slot, rows in result["rows"]:
                n, d, values, ok, bad = estimate(mode, slot, rows)
                print(name, mode, slot, n, "%.6f" % d, *(round(x, 6) for x in values), ok, bad)
                if mode == "once" and slot:
                    print("Other reader", square(values, d))
