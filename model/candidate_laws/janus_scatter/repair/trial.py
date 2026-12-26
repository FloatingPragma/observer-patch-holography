"""Reproduce the two interventions and predict masked dates."""

from collections import Counter
from hashlib import sha256
import json
from math import log, sqrt
from multiprocessing import Pool
from pathlib import Path
import sys

from . import dates
from .. import axis, order, panels, reader, sharp


HERE = Path(__file__).parent
SERIES = ((0, 44300000, 768), (1, 44310000, 256))
RULES = ("scatter", "reset", "routed")


def run(kernel, pool, level, first, count, rule):
    checks = Counter()
    axes = Counter()
    digest, start, transport = sha256(), sha256(), sha256()
    experiment = None
    args = [(seed, None) for seed in range(first, first+count)]
    for line, data in order.verified(kernel, rule, args, pool, level):
        digest.update(line)
        near, books = data["near"], data["books"]
        for h, book in enumerate(books):
            start.update(bytes(book[0][0]))
            axes.update(axis.observe(near, h, book))
            checks.update(sharp.delayed(near, h, book))
        for _, _, incoming, _ in reader.audit(data, rule):
            transport.update(bytes(x > 0 for row in incoming for x in row))
        if rule == "routed":
            if experiment is None:
                experiment = dates.Dates(near, len(books[0])-2, panels.groups(len(books)))
            experiment.add(books)
    result = dict(level=level, first=first, count=count, rule=rule, digest=digest.hexdigest(),
                  start=start.hexdigest(), transport=transport.hexdigest(),
                  repeat={k: [checks[k, 0], checks[k, 1]] for k in ("immediate", "own_axis", "delayed")},
                  axis=[[*k, v] for k, v in sorted(axes.items())])
    if experiment is not None:
        result["dates"] = experiment.finish()
    return result


def estimate(row):
    gap = variance = 0
    for name, sign in (("immediate", -1), ("delayed", 1)):
        values = row["repeat"][name]
        n = sum(values)
        gap += sign*values[1]/n
        variance += 1/n
    n = sum(x[-1] for x in row["axis"])
    (route, _), (masked, _) = axis.report(row["axis"])
    return gap, sqrt(log(480)*variance/2), n, route, sqrt(2*log(480)/n), masked


def report(rows):
    for row in rows:
        print(row["level"], row["rule"], *(round(x, 6) for x in estimate(row)), row["repeat"])
        if "dates" in row:
            result = row["dates"]
            for table in result["counts"]:
                print("   ", len(table)*row["count"], *map(sum, zip(*table, strict=True)))
            margins = list(dates.leads(result))
            print("  leads", len(margins), min(margins), sum(x <= log(5120) for x in margins))


if __name__ == "__main__":
    if sys.argv[1] == "--report":
        report(json.loads((HERE / "results.json").read_text()))
    else:
        with Pool(8) as pool:
            rows = []
            for series in SERIES:
                group = [run(sys.argv[1], pool, *series, rule) for rule in RULES]
                if len({(r["start"], r["transport"]) for r in group}) != 1:
                    raise ValueError("Different opening or sign path")
                rows.extend(group)
        print("[\n"+",\n".join(json.dumps(r, separators=(",", ":")) for r in rows)+"\n]")
