"""How many values of the previous sign does a local threshold reader require?"""

from fractions import Fraction
from itertools import permutations
import json
from .. import forecast, front, last_runs, packet

MARKS = (-1, 0, 1)


def constraints(arm):
    """Use only comparisons with a zero-difference edge as the other choice."""
    info, tape, h = arm
    loads = front._words(info)[:, :, -1] // 3 % 3
    edge = forecast.edges(info)
    for t in range(1, len(loads)):
        last = loads[t - 1]
        for i, row in enumerate(tape["lab"][t].tolist()):
            for j, k in permutations(row, 2):
                d = int(last[i] - last[j])
                if abs(d) != 1 or last[i] != last[k]:
                    continue
                meter = Fraction(
                    float(tape["close"][t - 1, edge[tuple(sorted((i, j)))]])
                )
                work = d * meter * (1 if i < j else -1)
                s = int(h[t - 1, i] + h[t - 1, j])
                # Use weak inequalities for both choices regardless of the ballot.
                yield (
                    s,
                    ("upper" if row.index(j) < row.index(k) else "lower"),
                    work,
                    [t + 1, i, j, k],
                )


def learn(arm):
    bounds = {s: {"lower": None, "upper": None} for s in MARKS}
    for s, kind, work, witness in constraints(arm):
        old = bounds[s][kind]
        if old is None or (work > old[0] if kind == "lower" else work < old[0]):
            bounds[s][kind] = (work, witness)
    return bounds


def check(arm, thresholds):
    """Use the old packet at each step, scoring the whole next list per observer."""
    info, tape, h = arm
    loads = front._words(info)[:, :, -1] // 3 % 3
    edge = forecast.edges(info)
    bad = total = 0
    for t in range(1, len(h)):
        for i, peers in enumerate(info["partners"]):

            def score(j):
                d = int(loads[t - 1, i] - loads[t - 1, j])
                if not d:
                    return Fraction(0)
                sign = int(h[t - 1, i] + h[t - 1, j])
                c = Fraction(float(tape["close"][t - 1, edge[tuple(sorted((i, j)))]]))
                return d * c * (1 if i < j else -1) - abs(d) * thresholds[sign]

            observed = tape["lab"][t, i].tolist()
            bad += int(sorted(peers, key=score, reverse=True) != observed)
            total += 1
    return total, bad


def report():
    ordinary = {k: tuple(arm) for k, *arm in packet.load()}
    bounds = learn(ordinary["1990003"])
    for a, b in zip(MARKS, MARKS[1:]):
        if bounds[a]["upper"][0] >= bounds[b]["lower"][0]:
            raise ValueError("thresholds not separated")
    # Simplest equally spaced levels in [0,1] in this class.
    grid = [Fraction(0), Fraction(1, 2), Fraction(1)]
    choices = {
        s: [x for x in grid if bounds[s]["lower"][0] <= x <= bounds[s]["upper"][0]]
        for s in MARKS
    }
    if any(len(c) != 1 for c in choices.values()):
        raise ValueError("nonunique code")
    costs = {s: c[0] for s, c in choices.items()}
    groups = {
        "source": [ordinary["1990003"]],
        "other_ordinary": [a for k, a in ordinary.items() if k != "1990003"],
        "conditioned": [arms["reply"] for _, _, arms in last_runs.load()],
        "thread_ordinary": [tuple(arm) for _, *arm in packet.load(True)],
    }

    def group(cases):
        def count(cost):
            rows = [check(arm, cost) for arm in cases]
            return dict(lists=sum(n for n, _ in rows), misses=sum(b for _, b in rows))

        return dict(
            n=len(cases),
            ternary=count(costs),
            constant=count(dict.fromkeys(MARKS, Fraction(1, 2))),
        )

    return dict(
        source=packet.digest(packet.BOOK),
        conditioned=packet.digest(last_runs.BOOK),
        bounds={
            str(s): {
                k: dict(exact=str(x), value=float(x), witness=w)
                for k, (x, w) in b.items()
            }
            for s, b in bounds.items()
        },
        costs={str(s): str(x) for s, x in costs.items()},
        comparisons={k: group(v) for k, v in groups.items()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
