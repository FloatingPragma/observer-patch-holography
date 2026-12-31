"""Mount four fixed exterior labels. No device action follows release."""
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FULL = run_path(str(HERE / "alias_run.py"))
LAB = FULL["LAB"]
LAYOUT = LAB["DESIGN"]["layout"]
SOURCES = (2026, 2028, 1576, 1578)


def prepare(level, reverse):
    _, _, old, original, coords = LAYOUT(5)
    _, _, rings, chart, sites = LAYOUT(level)
    units = rings[1][:7]
    at = {z: u for u, z in sites.items()}
    tags = [at[coords[u]] for u in SOURCES]
    assert set(tags).isdisjoint(units) and all(t % 2 == 0 for t in tags)

    def anchor(c, ring, u):
        return next(c[u][0].index(v) for v in ring if v in c[u][0])

    shifts = [anchor(chart, units, u)-anchor(original, old[1], v)
              for u, v in zip(units, old[1][:7], strict=True)]
    table = list(LAB["DESIGN"]["designs"](6))[2]
    base, nodes, _ = LAB["LAB"]["prepare"](level, reverse, chart, sites, rings, "---", table)
    assert not base.a.mask[list(nodes.values())].any()
    return base, nodes, units, shifts, [nodes[v] for v in tags]


def run(setup, amounts, doors, reverse, flipped, tagged=True):
    base, nodes, units, shifts, sources = setup
    local = [(k+j) % 3 for k, j in zip(doors, shifts, strict=True)]
    start = FULL["launch"](base, nodes, units, amounts, local)
    # Replace the template source placement, including the distant Level 5
    # defaults. Both arms have a fresh mask and the same contacts and stock.
    mask = start.a.mask.copy()
    mask.fill(0)
    if tagged:
        mask[sources] = (1, 2, 4, 8)
    priority = start.a.priority.copy()
    if flipped:
        priority = priority[:, ::-1].copy()
    bank = type(start)(replace(start.a, sources=sources if tagged else [],
                               mask=mask, priority=priority))
    bank.advance(reverse=reverse)
    assert bank.settled
    return {str(u): bank.words(i).tobytes() for u, i in nodes.items()}


def openings():
    raw = gzip.decompress((HERE / "aliases.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "c724ee63b0a961803a3e500f58366d5acd39cc995ec9a81db31fc0ef05383c1b"
    return [(amounts, doors) for amounts, doors, *_ in json.loads(raw)]


def main():
    starts = openings()
    data = {}
    strip = bytes(i % 8 for i in range(256))
    for level, reverse in ((5, False), (202, False), (202, True)):
        setup = prepare(level, reverse)
        for flipped in (False, True):
            catalog, trials = {}, []
            for amounts, doors in starts:
                books = run(setup, amounts, doors, reverse, flipped)
                blank = run(setup, amounts, doors, reverse, flipped, tagged=False)
                assert {u: w.translate(strip) for u, w in books.items()} == blank
                trials.append([catalog.setdefault(books[u], len(catalog)) for u in sorted(books)])
            name = f"{level}/{int(reverse)}/{int(flipped)}"
            data[name] = [sorted(books), [w.hex() for w in catalog], trials]
            print(name, len(trials), len(catalog), flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "passive.json.gz"
    if sys.argv[1:] == ["--record"] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
