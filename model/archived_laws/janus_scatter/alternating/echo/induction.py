"""One home learns a local truth table on 20 homes and tests it on 80."""

from collections import Counter, defaultdict
from hashlib import sha256
import json
from multiprocessing import Pool
import sys

from .forecast import RULES
from ... import law, order, reader


def observations(book, wiring):
    for r in range(3, len(book)-1):
        output, heard, _ = book[r]
        context = [book[r-2][0][0], book[r-1][0][0], *(w[0] for w in heard)]
        context.extend(reader.labels(w)[k] for w, (_, k) in zip(heard, wiring, strict=True))
        key = sum((x < 0) << j for j, x in enumerate(context))
        yield r, key, int(output[0] < 0)


def learn(counts):
    missing = sum(a+b == 0 for a, b in counts)
    conflicts = sum(min(a, b) for a, b in counts)
    if missing or conflicts:
        raise ValueError(f"{missing} unobserved, {conflicts} contradictions")
    table = tuple(int(b > 0) for _, b in counts)
    differences = [sum(table[x] != table[x ^ (1 << j)] for x in range(256) if not x & (1 << j))
                   for j in range(8)]
    return table, differences


def collect(kernel, pool, rule, level, first, n, table=None):
    near = law.network.levels()[level][0].across.tolist()
    wiring = reader.wiring(near)
    digest, openings = sha256(), sha256()
    histogram = [[0, 0] for _ in range(256)]
    short = defaultdict(lambda: [0, 0])
    errors = 0
    args = [(seed, None) for seed in range(first, first+n)]
    for line, data in order.verified(kernel, rule, args, pool, level=level):
        if near != data["near"]:
            raise ValueError("Wrong screen")
        digest.update(line)
        books = data["books"]
        for book in books:
            openings.update(bytes(book[0][0]))
        scanned = books[:1] if table is None else books
        for h, book in enumerate(scanned):
            for r, key, answer in observations(book, wiring[h]):
                histogram[key][answer] += 1
                short[h, r, key >> 1][answer] += 1
                if table is not None:
                    errors += table[key] != answer
    runs = Counter(a+b for a, b in histogram)
    result = dict(books=digest.hexdigest(), openings=openings.hexdigest(),
                  releases=n, examples=sum(map(sum, histogram)),
                  contexts=256-runs[0], least=min(runs), most=max(runs),
                  short_errors=sum(min(a, b) for a, b in short.values()))
    if table is None:
        table, result["differences"] = learn(histogram)
        result["outputs"] = "".join(map(str, table))
    else:
        result["errors"] = errors
    return table, result


def experiment(kernel):
    rows = []
    with Pool(8) as pool:
        for rule in RULES:
            table, train = collect(kernel, pool, rule, 0, 45500000, 2048)
            _, test = collect(kernel, pool, rule, 1, 45510000, 128, table)
            rows.append(dict(rule=rule, train=train, test=test))
    for stage in ("train", "test"):
        if rows[0][stage]["openings"] != rows[1][stage]["openings"]:
            raise ValueError("Unmatched openings")
    return rows


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), indent=2))
