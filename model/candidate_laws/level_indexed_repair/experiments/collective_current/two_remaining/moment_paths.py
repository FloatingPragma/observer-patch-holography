"""Follow actual shortfalls after a two-unit reading and test for a local trace."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
meter = run_path(str(HERE / "moments.py"))


def route(near, last, active):
    """Report each side that would miss a payment, using earlier doors only."""
    return sorted((u, near[u][(last[u] - k) % 3])
                  for u, count in active.items() for k in range(count))


def read_launch(near, rows, at, x, tally):
    """With a forecast frozen at launch, also track each actual clean step."""
    first = rows[at][1]
    model = {x: 2}
    hand = {u: b.last for u, b in first.items()}
    active = Counter(model)
    history = []
    end = "six"
    for j in range(1, 7):
        if at + j >= len(rows):
            end = "end"
            break
        if model and any(u not in near for u in model):
            model = {}
        original = route(near, hand, model)
        for u, count in model.items():
            hand[u] = (hand[u] - count) % 3
        model = Counter(v for u, v in original)

        before = rows[at + j - 1][1]
        forecast = route(near, {u: before[u].last for u in active}, active)
        if any(-1 in near[u] for u in active):
            end = "collector"
            break
        if any(v not in near for u, v in forecast):
            end = "edge"
            break
        # The next records enter only here.
        _, after, paid = rows[at + j]
        assert all(before[u].balance == n and after[u].balance == 3
                   for u, n in active.items())
        actual = sorted((u, v) for u in active for v in near[u] if v not in paid[u])
        assert actual == forecast
        tally["tested"] += 1
        tally["from_launch"] += int(actual == original)
        if j == 1:
            shifted = route(near, {x: (first[x].last + 1) % 3}, active)
            assert shifted != actual
            tally["shift_wrong"] += 1
        elif len(active) == 1:
            # At a meeting, two first choices on independent copies coincide.
            assert len(set(v for _, v in actual)) == 2
            tally["split_again"] += 1
        wanted = defaultdict(set)
        for u, v in forecast:
            assert u not in paid[v]
            wanted[v].add(u)
        if any(-1 in near[v] for v in wanted):
            end = "collector"
            break
        if any(set(near[v]) - set(paid[v]) != wanted[v] for v in wanted):
            end = "extra"
            break
        if any(before[v].balance < 3 for v in wanted):
            end = "reserve"
            break
        active = Counter(v for _, v in actual)
        history.append(actual)
        tally["clean"] += 1
        if len(active) == 1:
            tally["met"] += 1
    tally[end] += 1
    return history


def develop(near, x, senders):
    """Embed just the measured star of each sender. Reject a fold."""
    xy = {x: (0, 0)}
    rotation = {x: 0}
    queue = [x]
    for u in queue:
        if u not in senders:
            continue
        a, b = xy[u]
        sign = 1 - 2 * (u % 2)
        for i, v in enumerate(near[u]):
            if v not in near:
                return {}
            k = (rotation[u] + i) % 3
            dx, dy = meter["DIRECTIONS"][k]
            point = a + sign * dx, b + sign * dy
            turn = (k - near[v].index(u)) % 3
            if v not in xy:
                xy[v], rotation[v] = point, turn
                queue.append(v)
            elif xy[v] != point or rotation[v] != turn:
                return {}
    assert senders.keys() <= xy.keys()
    return xy if len(set(xy.values())) == len(xy) else {}


def trace(near, rows, at, x, history, tally):
    """Compare the two endpoint positions with subsequent first issues."""
    visits = Counter(u for step in history for u, _ in step)
    xy = develop(near, x, visits)
    if not xy:
        tally["outside"] += 1
        return None
    _, first, _ = rows[at]
    finish = at + len(history)
    for u, count in visits.items():
        gaps = sum(3 - len(paid[u]) for t, _, paid in rows[at + 1:finish + 1]
                   if u % 2 != t % 2)
        assert count <= gaps
        if count < gaps:
            tally["other"] += 1
            return None

    endpoints = [v for _, v in history[-1]]
    forecast = Counter()
    changed = {}
    for u, count in visits.items():
        side = first[u].last
        after = rows[finish][1][u].last
        assert after == (side - count) % 3
        if after == side:
            continue
        changed[u] = near[u][(after + 1) % 3]
        # Three successive omitted directions sum to zero.
        for i in range((side - after) % 3):
            v = near[u][(side - i) % 3]
            for k in (0, 1):
                forecast[k] += xy[v][k] - xy[u][k]
    a, b = [sum(xy[v][k] for v in endpoints) for k in (0, 1)]
    assert (a, b) == (forecast[0], forecast[1])
    bound = max(abs(a), abs(b), abs(a - b))
    assert bound <= len(changed)
    tally["eligible"] += 1
    tally["tight"] += int(bound == len(changed))
    tally["off_front"] += int(bool(changed.keys() - set(endpoints)))
    tally["between"] += int(bool(changed.keys() - {x, *endpoints}))
    for u, expected in changed.items():
        future = next((paid[u][0] for t, _, paid in rows[finish + 1:]
                       if u % 2 != t % 2 and paid[u]), None)
        if future is None:
            tally["censored"] += 1
        else:
            assert future == expected and future != near[u][(first[u].last + 1) % 3]
            tally["verified"] += 1
    return endpoints, changed, bound


def report():
    summaries = {2: Counter(), 202: Counter()}
    examples = {}
    last_chart = None
    for level, seed, near, rows in meter["recordings"]():
        counts = summaries[level]
        if near != last_chart:
            panels = [meter["Panel"](near, xy) for x in near if x % 2 == 0
                      and (xy := meter["regular"](near, x))]
            last_chart = near
        for at, (t, state, _) in enumerate(rows):
            if t % 2:
                continue
            launches = meter["check"](panels, state, counts)
            counts["distinct"] += len(launches)
            for x in sorted(launches):
                moves = read_launch(near, rows, at, x, counts)
                counts["survived_" + str(len(moves))] += 1
                if moves:
                    finding = trace(near, rows, at, x, moves, counts)
                    if finding is not None:
                        key = level, len(moves)
                        examples.setdefault(key, (seed, t, x, moves, finding))
    return summaries, examples


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    results, examples = report()
    for level, row in results.items():
        print(level, row)
    for key in sorted(examples):
        print(key, examples[key])
