"""Two angular readers of one contact, on actual settlements of Janus Interval."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import bit, check, encoded, neighbours
from . import angles, orientation, reading, returns, rule, transfer, trial

RECORD = Path(__file__).with_name("shared.json")
AGES = (1, 2, 3, 4, 5, 11)


def openings(near):
    candidates = reading.lifts(near, (1 << len(near))-1)
    return sorted(x for x in candidates
                  if all(reading.edge(x, i, v).bit_count() == 1 for i, v in enumerate(near)))


def angle(entry, reply):
    return angles.contrast(rule.signed(entry[1]), rule.signed(entry[2]), rule.signed(reply[0]))


def observe(books):
    return [[angle(log[0].reply, e.reply) for e in log[1:-1]] for log in books]


def shortcut(run):
    records = [[0, 0, 0] for _ in range(4)]
    for seed in range(14888000, 14888024):
        for log in run(seed):
            for m, old, new in zip(trial.actions(log), log[:-2], log[1:-1], strict=True):
                b, a, p = map(rule.signed, old.reply)
                if rule.signed(new.reply[0]) == rule.network.opp[p]:
                    records[m][1] += rule.janus.aligned(p, a)
                    records[m][2] += rule.janus.aligned(p, b)
                records[m][0] += 1
    return records


def matching(run, near):
    launches = openings(near)
    pairs = [[(i, j) for i, row in enumerate(near) for j in row
              if i < j and ((x >> i) ^ (x >> j)) & 1] for x in launches]
    assignments, excluded = [], []
    results = {}
    for mode in ("shared", "local"):
        ages = [Counter() for _ in range(11)]
        for index, x in enumerate(launches):
            first = [Counter() for _ in pairs]
            for offset in range(60 if mode == "shared" else 16):
                books = run(14889000+index*100+offset, x, mode)
                data = observe(books)
                for k, group in enumerate(pairs):
                    first[k].update(11*data[i][0]+data[j][0] for i, j in group)
                for t, histogram in enumerate(ages):
                    histogram.update(11*data[i][t]+data[j][t] for i, j in pairs[index])
            scores = [angles.score(hist, angles.table(1, True)) for hist in first]
            scores.append(angles.score(first[0], angles.table(1, False)))
            assignments.append(angles.select(scores))
            excluded.append(sum(n for k, n in first[index].items()
                                if angles.table(1, True)[k] == 0))
        results[mode] = {str(t): [ages[t-1][i] for i in range(121)] for t in AGES}
        if mode == "shared":
            results["ages"] = [angles.select([angles.score(h, angles.table(t, True))
                                               for t in range(12)]) for h in ages]
    return dict(openings=[hex(x) for x in launches], assignments=assignments,
                excluded=excluded, **results)


def free(run, near):
    groups = [Counter() for _ in range(4)]
    pairs = Counter()
    for seed in range(14890000, 14890032):
        books = run(seed, mode="shared")
        data = observe(books)
        # Reconstruct the active contacts before evaluating the first new answer.
        active = [[j for j, word in log[1].received if bit(log[0].reply) != bit(word)]
                  for log in books]
        for i, row in enumerate(active):
            groups[len(row)][data[i][0]] += 1
            if len(row) == 1 and i < row[0] and active[row[0]] == [i]:
                pairs[11*data[i][0]+data[row[0]][0]] += 1
        assert all(j in near[i] for i, row in enumerate(active) for j in row)
    return dict(groups=[[hist[c] for c in angles.CODES] for hist in groups],
                isolated=[pairs[i] for i in range(121)])


def probe(run, near):
    x = transfer.CASES[-1]
    result = []
    for seed in range(14890100, 14890108):
        devices = [orientation.Instrument(i == 43, 2 if i == 45 else None) for i in range(80)]
        quiet = run(seed, x, "shared")
        books = run(seed, x, "shared", instruments=devices)
        for log, control in zip(books, quiet, strict=True):
            for e, c in zip(log[:-1], control[:-1], strict=True):
                assert [(p.x, rule.signed(p)) for p in e.reply] == [
                    (p.x, rule.signed(p)) for p in c.reply]
        result.append(list(returns.detect(near, 43, books[43])))
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    near = neighbours(1)
    pages, journals = sha256(), sha256()
    count = 0

    def run(seed, launch=None, mode="full", **kwargs):
        nonlocal count
        books = rule.settle(1, seed, launch, mode, **kwargs)
        check(books, near)
        pages.update(encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        count += 1
        return books

    return dict(shortcut=shortcut(run), matching=matching(run, near), free=free(run, near),
                returns=probe(run, near), count=count,
                pages=pages.hexdigest(), journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect()))
