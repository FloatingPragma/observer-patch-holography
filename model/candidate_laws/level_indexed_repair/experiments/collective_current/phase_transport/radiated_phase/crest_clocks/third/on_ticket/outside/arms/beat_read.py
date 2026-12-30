"""Read the two clocks from P's side, given only the announced P ordinals."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "beat_forecast.py"))
F, P, LEFT, RIGHT = (LAB[k] for k in ("F", "P", "LEFT", "RIGHT"))
ROUTES = ((P, LEFT), (P, 63201, RIGHT))


class Receiver:
    """Parse local credit changes independently of the signed passage reader."""

    def __init__(self, panel):
        self.arrival, self.issue = {}, {}
        for u, (near, order, word) in panel.items():
            counts = Counter()
            intake = 0
            receiving = False
            for t in word:
                assert 0 <= t < 6
                counts[t] += 1
                if t >= 3:
                    intake += int(not receiving)
                    self.arrival[order[t - 3], u, counts[t]] = intake
                    receiving = True
                elif intake:
                    # Each enrolled sender clears its extras on the first visit.
                    payments = self.issue.setdefault((u, intake), {})
                    assert near[t] not in payments
                    payments[near[t]] = counts[t]
                    receiving = False

    def follow(self, route, ordinal):
        sender = F
        for index, receiver in enumerate(route):
            i = self.arrival[sender, receiver, ordinal]
            if receiver == route[-1]:
                return i
            sender = receiver
            ordinal = self.issue.get((sender, i), {}).get(route[index + 1])
            if ordinal is None:
                return None

    def replies(self, u, i):
        for v, n in self.issue.get((u, i), {}).items():
            j = self.arrival.get((u, v, n))
            if j is None:
                continue
            m = self.issue.get((v, j), {}).get(u)
            if m is not None and self.arrival[v, u, m] == i + 1:
                yield v

    def read(self, route, mark):
        a, b = (self.follow(route, n) for n in (mark, mark + 1))
        if a is None or b is None:
            return None, False
        assert b > a
        witnesses = [set(self.replies(route[-1], i)) for i in range(a, b)]
        if not all(witnesses):
            return None, False
        return b - a, bool(set.intersection(*witnesses))


def compare(panel, predictions):
    assert not {F, LAB["R"], LAB["B"]}.intersection(panel)
    clocks = Receiver(panel)
    paths = LAB["Paths"](panel)
    for mark, (target, n, forward) in predictions.items():
        answers = {route[-1]: clocks.read(route, mark) for route in ROUTES}
        live = {u: t for u, (t, _) in answers.items() if t is not None}
        fixed = sum(same for _, same in answers.values())
        signed = paths.length((F, P, mark), (F, P, mark + 1))
        raw = clocks.arrival[F, P, mark + 1] - clocks.arrival[F, P, mark]
        correct = None if target is None else (live.get(target) == 2 if target else not live)
        yield mark, target, n, forward, live, fixed, signed, raw, correct


def check():
    rows = LAB["load"]()
    forecasts = LAB["forecasts"](rows)
    assert LAB["digest"](forecasts) == LAB["COMMITMENT"]
    totals = [Counter(), Counter()]
    readings = [Counter(), Counter()]
    for key, row in rows.items():
        turned = not key.endswith("/0")
        counts, breakdown = totals[turned], readings[turned]
        panel = LAB["arm"](row, 0)
        assert set(panel).isdisjoint(row["arms"][1] + row["arms"][2])
        for _, target, n, forward, live, fixed, signed, raw, correct in compare(panel, forecasts[key]):
            assert not fixed
            if signed is not None and n is not None:
                assert signed == n
            if live:
                assert set(live.values()) == {2} and n == 4
            counts[correct] += 1
            counts["both"] += int(len(live) == 2)
            counts["neither"] += int(not live)
            counts.update(live.keys())
            counts["forward"] += forward
            counts["wrong clock"] += int(bool(live) and correct is False)
            breakdown[n, signed, raw] += 1
    assert totals[0] == Counter({
        True: 249, None: 35, LEFT: 88, RIGHT: 184, "both": 72, "neither": 84, "forward": 213,
    })
    assert totals[1] == Counter({
        True: 79, False: 16, None: 1, LEFT: 48, RIGHT: 75, "both": 44, "neither": 17,
        "forward": 90, "wrong clock": 9,
    })
    assert readings[0] == Counter({
        (4, 4, 2): 200, (8, 8, 3): 7, (8, None, 3): 26, (10, None, 3): 6,
        (12, None, 3): 10, (None, 8, 3): 7, (None, None, 3): 26, (None, None, 2): 2,
    })
    assert readings[1] == Counter({
        (4, 4, 2): 85, (4, None, 2): 1, (8, 8, 3): 4, (8, 8, 2): 1,
        (10, None, 3): 2, (12, None, 3): 2, (None, None, 3): 1,
    })
    print("Ordinary 249/249 with 35 refusals. Turned 79/95 with one refusal.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
