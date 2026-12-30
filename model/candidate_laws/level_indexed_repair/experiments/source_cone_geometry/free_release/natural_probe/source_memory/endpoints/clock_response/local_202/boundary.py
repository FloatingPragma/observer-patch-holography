"""Use individual outward and inward boundary tickets to dispense with the clocks."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def inverse(sites, chart):
    rows = [
        [Q(3 * (h == j) - (j in chart[h][0])) for j in sites]
        + [Q(h == j) for j in sites]
        for h in sites
    ]
    k = len(sites)
    for i in range(k):
        v = rows[i][i]
        assert v > 0
        rows[i] = [x / v for x in rows[i]]
        for j in range(k):
            if j == i or rows[j][i] == 0:
                continue
            f = rows[j][i]
            rows[j] = [a - f * b for a, b in zip(rows[j], rows[i], strict=True)]
    return {
        h: dict(zip(sites, row[k:], strict=True))
        for h, row in zip(sites, rows, strict=True)
    }


def recover(sites, chart, inv, before, after, records):
    inward, outward = R["flux"](records, sites, chart)
    total = sum(outward.values()) - sum(inward.values())
    rest = {h: (after[h] - before[h]) % 3 for h in sites}
    extras = {
        (h, chart[h][0][(before[h] + i) % 3]) for h in sites for i in range(rest[h])
    }
    forcing = {
        h: inward[h] - rest[h] + sum((v, h) in extras for v in chart[h][0])
        for h in sites
    }
    fixed = {}
    for v, h, _, pair in records:
        turns = len(bytes.fromhex(pair[0])) - int((h, v) in extras)
        assert turns >= 0 and (h not in fixed or fixed[h] == turns)
        fixed[h] = turns
    base = {h: sum(row[v] * forcing[v] for v in sites) for h, row in inv.items()}
    candidates = []
    for p in [None] if total == 0 else sites:
        value = {h: x + (total * inv[h][p] if total else 0) for h, x in base.items()}
        if any(v.denominator != 1 or v < 0 for v in value.values()):
            continue
        if all(value[h] == turns for h, turns in fixed.items()):
            candidates.append((p, total))
    return candidates


def check():
    book = R["LOCAL"]["load"](HERE / "books.json.gz")
    chart = {int(h): v for h, v in book["chart"].items()}
    for r in (3, 5):
        edges = book["results"][0]["cases"][0]["edges"][str(r)]
        cut = {tuple(sorted((v, h))) for v, h, _, _ in edges}
        seen = {0}
        pending = [0]
        while pending:
            h = pending.pop()
            for v in chart[h][0]:
                if v not in seen and tuple(sorted((v, h))) not in cut:
                    seen.add(v)
                    pending.append(v)
        sites = sorted(seen)
        inv = inverse(sites, chart)
        for prep in book["results"]:
            before = R["directions"](prep["before"], sites, chart)
            for trial in prep["cases"]:
                after = R["directions"](trial["after"], sites, chart)
                pairs = recover(
                    sites, chart, inv, before, after, trial["edges"][str(r)]
                )
                h, n = trial["truth"]
                true = (h, n) if h in sites and n else (None, 0)
                assert pairs == [true]
                print(r, trial["truth"], "boundary-only alternatives", pairs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
