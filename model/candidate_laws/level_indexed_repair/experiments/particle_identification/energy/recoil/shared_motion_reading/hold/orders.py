"""What the launcher and the first payee at the other exit can decide together."""

from collections import Counter
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "read.py"))
load = BASE["load"]
WORK = BASE["WORK"]


def selected_length(n, priority, fork, relay):
    return n if priority.index(fork) < priority.index(relay) else n+2


def decode(n, pilot, first_is_fork):
    """Use only the two local answers and the commissioned path length."""
    if first_is_fork:
        return "early"
    late = "joint" if n == 2 else "pilot"
    return "late" if pilot == late else "together"


def meter(book, guide, old, baseline, distance):
    """Check all paired tickets, then isolate the two local answers."""
    charts = book["charts"]
    events = WORK["bilateral"](book["pages"], charts)
    ordinary = WORK["bilateral"](baseline["pages"], baseline["charts"])
    path, trap = old["path"], old["trap"]
    a, fork, x = path[0], path[-1], old["inner"][3]
    assert len(bytes.fromhex(book["digest"])) == 32
    assert book["controls"] == baseline["controls"]
    assert book["tests"] == {str(x): baseline["tests"][str(x)]}
    for assays, amounts in ((book["controls"], [3, 2, 1]), (book["tests"][str(x)], [4, 3])):
        assert [WORK["assay"](r, x, charts) for r in assays] == amounts
    if not distance:
        assert events == ordinary and book["pages"] == baseline["pages"]
        return
    line = guide[:distance+1]
    y, u = line[:2]
    assert y == trap
    lane = 2027 ^ a
    stop = (1996 if len(path) == 3 else 2033) ^ lane
    assert set(events) == set(ordinary) | set(line) | {stop}
    assert (set(line) | {stop}).intersection(ordinary) == {trap}
    assert events[stop] == [(False, u)]
    for j in range(1, len(line)):
        paid = [] if j == distance else [(False, line[j+1])]
        paid.append((True, line[j-1]))
        if j == 1:
            paid.extend([(False, y), (True, stop)])
        assert events[line[j]] == paid
    assert len(events[y]) == 3 and events[y][-1] == (True, u)
    assert set(events[y][:2]) == {(False, fork), (False, u)}
    for site, previous in ordinary.items():
        if site == trap:
            assert previous == [(False, fork)]
        else:
            assert events[site] == previous
            assert book["pages"][str(site)] == baseline["pages"][str(site)]
    # Only now read the two local comparisons. The assay and the rest of the
    # matched books never enter the classifier.
    local = [("out" if out else "in", v) for out, v in events[a]]
    pilot = BASE["classify"](local, path[1], old["outer"][1])
    return pilot, events[y][0][1] == fork


def check():
    originals = load(BASE["ROUND"] / "books.json.gz")
    original = load(HERE / "books.json.gz") | load(HERE / "pilot.json.gz")
    data = load(HERE / "side.json.gz")
    assert set(data) == set(original) and len(data) == 16
    counts = Counter()
    for key, settings in data.items():
        lane, length, _, clock, _ = key.split("/")
        n = int(length)
        old = originals[key]
        fork = old["path"][-1]
        sites = [1994, 1999, 1992, 2033, 1936] if n == 2 else [2037, 2038, 2035, 1940, 1943, 1938]
        line = [u ^ int(lane) for u in sites]
        priority = old["priority"][str(line[0])]
        choice = selected_length(n, priority, fork, line[1])
        assert set(settings) == {"0", str(n), str(n+2)}
        for distance, trials in settings.items():
            assert set(trials) == {"early", "together", "late"}
            answers = []
            for name, row in trials.items():
                assert row["charts"][str(line[0])][1] == priority
                baseline = original[key][name]
                result = meter(row, line, old, baseline, int(distance))
                counts["full ticket comparisons"] += 1
                if result is None:
                    counts["dark"] += 1
                    continue
                pilot, trap = result
                answers.append((pilot, trap))
                if int(distance) != choice:
                    counts["control"] += 1
                    continue
                assert trap == (name == "early")
                counts["selected"] += 1
                if clock == "outer":
                    assert decode(n, pilot, trap) == name
                    counts["short classification"] += 1
                else:
                    _, _, assignments = BASE["read"](old, baseline, clock)
                    eligible = {who for who, _ in assignments}
                    assert eligible == {"early": {"target"}, "together": {"target", "driver"},
                                        "late": {"driver"}}[name]
                    assert all(who == caught for who, caught in assignments)
                    if name != "together":
                        assert eligible == ({"target"} if trap else {"driver"})
                        counts["long separated"] += 1
            if int(distance) == choice:
                assert len(set(answers)) == (3 if clock == "outer" else 2)
                assert len({a for a, _ in answers}) == (2 if clock == "outer" else 1)
                assert len({b for _, b in answers}) == 2
            elif answers:
                assert len({b for _, b in answers}) == 1
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(check())
