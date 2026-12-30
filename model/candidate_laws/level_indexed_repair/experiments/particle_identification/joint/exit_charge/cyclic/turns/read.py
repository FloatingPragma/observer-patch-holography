"""Audit local books independently, then identify the turns from exterior receipts."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TOUR = (HERE / "PLAN.md").read_text(encoding="utf-8").split("```text\n")[1].splitlines()[0]
PANELS = ((0, 1), (2, 5))
PREDICTED = (
    ((1, 2), (6, 3), (6, 2), (3, 2), (1, 3)),
    ((3, 6), (2, 1), (3, 1), (1, 6), (2, 4)),
)
AFTER = {"A": (1, 2, 4, 0, 3), "B": (1, 3, 0, 4, 2)}
COST = {"A": (10, 1, 16, 1, 12), "B": (10, 1, 1, 12, 16)}


def positions(word, payer, pilot):
    """Use only the six intervals inside each group of seven paid marks."""
    parts = word.split(bytes([pilot]))
    assert len(parts) % 7 == 1 and not parts[0] and not parts[-1]
    result = []
    for k in range(1, len(parts), 7):
        windows = parts[k:k+6]
        assert b"".join(windows) == bytes([payer])
        result.append(windows.index(bytes([payer])) + 1)
    return result


def detect(data, books, panel):
    readings = []
    for j in PANELS[panel]:
        u = data["rim"][j]
        priority = data["roster"][str(u)][1]
        pilot = data["pilots"][(0, 1, 2, 5).index(j)]
        readings.append(positions(
            bytes.fromhex(books[str(u)]), 3 + priority.index(data["ring"][j]),
            3 + priority.index(pilot),
        ))
    return [PREDICTED[panel].index(pair) for pair in zip(*readings, strict=True)]


def audit(data, case, script, absorb=True, *, extended=False, cadence=None):
    """Follow one funded flight at a time, consuming both ends of every payment."""
    ring, rim, pilots = (data[key] for key in ("ring", "rim", "pilots"))
    roster = {int(k): row for k, row in data["roster"].items()}
    words = {int(k): bytes.fromhex(raw) for k, raw in case["books"].items()}
    for j, u in enumerate(ring):
        row, _, first = roster[u]
        assert row[first:] + row[:first] == [ring[j-1], ring[(j+1) % 6], rim[j]]
    for i, u in zip((0, 1, 2, 5), pilots, strict=True):
        assert rim[i] in roster[u][0]
    steps, issues = Counter(), Counter()
    held = set(ring + pilots)
    collected = 0

    def take(u):
        steps[u] += 1
        return words[u][steps[u]-1]

    def pay(u):
        nonlocal collected
        row, _, first = roster[u]
        d = take(u)
        assert d == (first + issues[u]) % 3
        issues[u] += 1
        v = row[d]
        if v is None:
            assert not absorb
            collected += 1
        else:
            assert take(v) == 3 + roster[v][1].index(u)
        return v

    def ask(i):
        u = ring[i]
        hits = []
        while True:
            v = pay(u)
            if u in ring and v in rim:
                hits.append(rim.index(v))
            if v is None or v not in held:
                if v is not None and not absorb:
                    held.add(v)
                if absorb:
                    assert v in rim and hits == [rim.index(v)]
                return tuple(hits)
            u = v

    def mark(index):
        if absorb:
            for j, u in enumerate(pilots):
                repeats = cadence[j][index] if cadence else 1
                for _ in range(3 * repeats):
                    # A marker can pay another pilot. Withdraw each such job.
                    assert pay(u) not in ring

    def survey(order=range(6)):
        mark(0)
        response = []
        for k, i in enumerate(order, start=1):
            response.append(ask(i))
            mark(k)
        return tuple(response)

    costs = []
    surveys = [survey()]
    for task in script:
        if isinstance(task, str):
            for count in range(1, 41):
                ask({"A": 2, "B": 5}[task])
                if all(issues[ring[i]] % 3 == 0 for i in (0, 1, 3)):
                    costs.append(count)
                    break
            else:
                raise AssertionError("Missing stop")
        else:
            for i in task:
                ask(i)
        surveys.append(survey())
    if extended:
        surveys.append(survey((1, 2, 3, 4, 5, 0)))
        exits = (ask(3), ask(5))
    if "purchase" in case:
        assert all(steps[u] == len(w) for u, w in words.items())
        for u, raw in case["purchase"].items():
            words[int(u)] = words.get(int(u), b"") + bytes.fromhex(raw)
        assert (ask(3), ask(5)) == ((5,), (4,))
    assert costs == case["costs"] and collected == case["collected"]
    assert dict(steps) == {u: len(w) for u, w in words.items()}
    if not absorb:
        return surveys[-1]
    assert all(len(set(s)) == 6 for s in surveys)
    if extended:
        return surveys, exits
    if cadence is not None:
        return surveys
    answers = [detect(data, case["books"], i) for i in (0, 1)]
    assert answers[0] == answers[1] and len(answers[0]) == len(surveys)
    for x, row in zip(answers[0], surveys, strict=True):
        for table, pair in zip(PREDICTED, PANELS, strict=True):
            assert table[x] == tuple(row.index((j,)) + 1 for j in pair)
    return answers[0]


def blind(maps):
    """Choose trial indices from the plan alone, before using the two held inputs."""
    expected = [tuple(range(5))]
    for c in TOUR:
        expected.append(tuple(AFTER[c][i] for i in expected[-1]))
    a = AFTER["A"]
    enrolled = {
        tuple(p[a[p.index(i)]] for i in range(5)) for p in expected
    }
    by_first_three = {p[:3]: p[3:] for p in enrolled}
    assert len(by_first_three) == len(enrolled) == 12
    trials = [i for i, p in enumerate(expected) if p in enrolled]
    assert len(trials) == 24
    for i in trials:
        assert by_first_three[maps[i][:3]] == maps[i][3:]


def check(data):
    cases = data["cases"]
    for seq, u, v, expected in (("AB", 2, 5, 3), ("BA", 5, 2, 2)):
        assert audit(data, cases[seq], seq) == [0, 1, expected]
        assert cases[seq]["costs"] == [10, 1]
        assert audit(data, cases[seq + "-fixed"], [[v] + [u]*10]) == [0, expected]
        free = audit(data, cases[seq + "-free"], [[u]*10 + [v]], False)
        assert any(len(row) > 1 for row in free)
        assert cases[seq + "-free"]["collected"] == int(u == 2 and data['ring'][0] != 0)
    script = (TOUR + "A") * 5
    readings = audit(data, cases["tour"], script)
    assert readings[0] == readings[-1] == 0 and len(TOUR) == 120
    for i, c in enumerate(script):
        assert cases["tour"]["costs"][i] == COST[c][readings[i]]
        assert readings[i+1] == AFTER[c][readings[i]]
    # Group the five passages by the first detector answer of each passage.
    columns = {readings[k]: readings[k:k+121] for k in range(0, 605, 121)}
    assert sorted(columns) == list(range(5))
    maps = list(zip(*(columns[i] for i in range(5)), strict=True))
    blind(maps)
    assert maps[0] == maps[-1] == tuple(range(5))
    assert len(set(maps)) == 60
    assert set(zip(maps[:-1], TOUR, strict=True)) == {
        (p, c) for p in maps for c in "AB"
    }
    return maps


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(data) == {"0", "4", "5"}
    assert data["4"]["cases"] == data["5"]["cases"]
    runs = [check(data[k]) for k in ("0", "4", "5")]
    assert runs[0] == runs[1] == runs[2]
    print("Both independent panels agree at all 606 surveys on all three mounts.")
    return runs[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run_path(str(HERE / "frames.py"))["verify"](main())
