"""Conditional means from first readings. All arithmetic on loads is dyadic."""

from fractions import Fraction
import json
from ..unison_reply import packet, front
from ..unison_loom.reader import layout
from . import cone_runs as C

SEED, SITE = 202612765, 2
SENSORS = ((4, 0), (11, 2))


def mean(info, first_words, closes, signs):
    loads = (first_words[:, -1] // 3 % 3).astype(int)
    ballots = info["ballots"]
    pairs = layout(info).pair

    def priority(e):
        a, b = pairs[e]
        x = int(loads[a] - loads[b])
        score = x * float(closes[e]) - abs(x) * (1 + int(signs[a]) + int(signs[b])) / 2
        return score, *sorted((ballots[a], ballots[b]), reverse=True)

    expectation = list(map(Fraction, loads.tolist()))
    visits = [[] for _ in loads]
    values = [[] for _ in loads]
    for e in sorted(range(len(pairs)), key=priority, reverse=True):
        a, b = map(int, pairs[e])
        value = (expectation[a] + expectation[b]) / 2
        for i, j in ((a, b), (b, a)):
            visits[i].append(j)
            values[i].append(str(value))
            expectation[i] = value
    return dict(visits=visits, values=values)


def forecast():
    i, t, h = C.originals()[SEED]
    if SITE not in C.isolated((i, t, h)):
        raise ValueError("not isolated")
    results = []
    for pol in (1, -1):
        signs = h[0].copy()
        signs[SITE] = pol
        results.append(mean(i, front._words(i)[0], t["close"][0], signs))
    changes = []
    for q, slot in SENSORS:
        a, b = [Fraction(r["values"][q][slot]) for r in results]
        changes.append(str(a - b))
    return dict(
        receipt=packet.digest(C.A.paths("fit")[0]), arms=results, changes=changes
    )


if __name__ == "__main__":
    data = forecast()
    path = C.HERE / "signal_mean.json"
    path.write_text(json.dumps(data, indent=2) + "\n")
    print(data["changes"])
