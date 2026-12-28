"""Calibrate from anonymous first blocks, then score both priority orders."""

from hashlib import sha256
import json
from pathlib import Path
from subprocess import PIPE, Popen
import sys

from .recover import predict, recover


CASES = ("neighbours", "deadline", "receipt")


def digest(value):
    return sha256(json.dumps(value, separators=(",", ":"), sort_keys=True).encode()).hexdigest()


def certificates(order):
    """Produce and verify disjoint lower rows and a covering set of equal size."""
    rows = {b: {b} | {j for j, _ in filter(None, row)}
            for b, row in enumerate(order) if None in row}
    covers = {}
    for b, row in rows.items():
        for i in row:
            covers.setdefault(i, set()).add(b)
    todo, lower, panel = set(rows), [], []
    while todo:
        b = min(todo, key=lambda x: (len(set.union(*(covers[i] for i in rows[x])) & todo), x))
        i = min(rows[b], key=lambda j: (-len(covers[j] & todo), j))
        lower.append(b)
        panel.append(i)
        todo -= covers[i]
    packed = [i for b in lower for i in rows[b]]
    if (len(packed) != len(set(packed)) or len(set(panel)) != len(lower)
            or any(not row.intersection(panel) for row in rows.values())):
        raise ValueError("No matching certificates found")
    return lower, panel


def forecasts(order, first, begins):
    n = len(order)
    degrees = [3-row.count(None) for row in order]
    flipped = [[None if not e else [e[0], degrees[e[0]]-1-e[1]] for e in row]
               for row in order]
    for inputs in ({7: 3761, n//3: 29, n-2: 111}, {0: 1000, n//2: 207, n-1: 53}):
        grants = [inputs.get(i, 0) for i in range(n)]
        words = predict(order, first, begins, grants)
        reverse = predict(flipped, first, begins, grants)
        ties = dict(silent=0, leaf=0, middle=0, other=0)
        for degree, word, control in zip(degrees, words, reverse, strict=True):
            if word == control:
                if not word:
                    ties["silent"] += 1
                elif degree == 1:
                    ties["leaf"] += 1
                elif degree == 3 and set(word).isdisjoint((3, 5)) and 4 in word:
                    ties["middle"] += 1
                else:
                    ties["other"] += 1
        yield (grants, ties, [sha256(w).hexdigest() for w in words],
               [sha256(w).hexdigest() for w in reverse])


def survey(directory, name):
    driver = Path(__file__).with_suffix(".mjs")
    runs, blocks = [], []
    with Popen(["node", str(driver), str(directory), name], text=True,
               stdin=PIPE, stdout=PIPE) as worker:
        def request(kind, pay):
            print(json.dumps([kind, pay]), file=worker.stdin, flush=True)
            return json.loads(worker.stdout.readline())

        def ask(kind, pay):
            result = request(kind, pay)
            data = result.pop("data")
            runs.append([kind, result])
            blocks.append([digest(pay), data])
            return data

        n = int(worker.stdout.readline())
        first, begins, order, colors = recover(n, ask)
        lower, panel = certificates(order)
        # Finish both forecasts before asking for the chart check or any test book.
        expected = list(forecasts(order, first, begins))
        if request("audit", order) is not True:
            raise ValueError("Contact mismatch")
        scores = []
        for grants, ties, words, reverse in expected:
            trial = {"ties": ties}
            for kind, prediction in (("held", words), ("control", reverse)):
                actual = request(kind, grants)
                if actual.pop("data") != prediction:
                    raise ValueError(f"{name} {kind} forecast failed")
                trial[kind] = dict(actual, forecast=digest(prediction))
            scores.append(trial)
        worker.stdin.close()
        if worker.wait():
            raise RuntimeError(f"Replay failed on {name}")
    result = dict(name=name, active=n, colors=colors, probes=len(runs),
                  payments=sum(x["payments"] for _, x in runs), releases=digest(runs),
                  responses=digest(blocks), chart=digest(order), readers=len(panel),
                  certificate=digest([lower, panel]), scores=scores)
    if name == "neighbours":
        result["blocks"] = blocks
    return result


if __name__ == "__main__":
    for case in CASES:
        print(json.dumps(survey(sys.argv[1], case), separators=(",", ":")), flush=True)
