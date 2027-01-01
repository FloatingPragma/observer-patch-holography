"""Predict five books from the other readers. Only the audit opens the targets."""

from collections import Counter
from itertools import combinations
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "blind.py"))
TRIALS = D["TRIALS"]
R, S = TRIALS["R"], TRIALS["S"]
ORIGINS = ((29, 102), (14, 153), (16, 86))
ARMS = {"A": S["A"], "B": S["B"]}
H = D["HIDDEN"]


def archive(folder, name, digest):
    raw = decompress((folder / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def report(words, sink):
    """Copies of 75's own new receipts that have reached each receipt at 110."""
    pred = R["H"]["graph"](words, sink)
    past = set()
    readings = []
    credit = 0
    for j, (inc, _) in enumerate(words[110]):
        if not inc:
            continue
        todo = [(110, j)]
        while todo:
            e = todo.pop()
            if e in past:
                continue
            past.add(e)
            u, i = e
            if u == 75:
                credit += words[u][i][0]
            todo.extend(pred[e])
        readings.append(credit)
    return readings


def decode(panel, expand=False):
    exterior, residents, hidden = D["prepare"](panel)
    assert residents[75] == 40 and residents[110] == 11
    assert all(
        len(set(a)) == 3 and set(a) == set(b) and 0 <= i < 3
        for a, b, i in hidden.values()
    )
    info = D["boundary"](exterior, residents, hidden, expand)
    results = [
        D["infer"](exterior, residents, hidden, launch, info) for launch in ORIGINS
    ]
    if None in results:
        assert results == [None] * 3
        return None
    books, depths, total, direct = results[0]
    for w, d, n, m in results[1:]:
        assert w == books and n == total
        assert all(d[v] == [1 + x for x in depths[v]] for v in H)
    marks = report(exterior | books, panel[1]["sink"])
    return books, depths, total, direct, marks


def disclosed(key, entry, source):
    mode, arm, pair = key.split("/")
    row = source[S[arm]]
    start = row["start"].copy()
    roster = row["roster"].copy()
    for u, (out, order, opening) in entry["extra"].items():
        assert u not in roster and u not in start
        start[u] = opening
        roster[u] = [out, order]
    if mode == "turn":
        roster["79"] = [roster["79"][0], roster["79"][1][::-1]]
    ports = {int(k): v for k, v in roster.items()}
    w = {
        int(k): S["answer"](int(k), bytes.fromhex(t), ports)
        for k, t in entry["words"].items()
    }
    assert not w.keys() & H
    return w, dict(start=start, roster=roster, sink=row["sink"])


def forecast(more=False):
    raw = (R["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    source = json.loads(decompress(raw))
    trials = archive(
        HERE,
        "outside",
        "c67e7dba7dc74d32df63c0830a65092274b88d5249842d23cf757eafd62fff69",
    )
    assert set(trials) == {
        f"{m}/{a}/{p}"
        for m in ("turn", "plain")
        for a in ARMS
        for p in ("0-5", "12-31", "14-29", "27-71")
    }
    if more:
        others = archive(
            HERE,
            "more-outside",
            "9cc39275405767fc1cb806c4524f6228292f8767e25cd9d1d08fbbf1652751b9",
        )
        assert not others.keys() & trials.keys()
        assert {k for k in trials.keys() | others.keys() if k.startswith("plain/")} == {
            f"plain/{a}/{x}-{y}"
            for a in ARMS
            for x, y in combinations(TRIALS["C"]["BUYERS"], 2)
        }
        trials = others
    panels = {k: disclosed(k, r, source) for k, r in trials.items()}
    estimates = {}
    for k, pa in panels.items():
        old = decode(pa)
        extended = decode(pa, True)
        if old is not None:
            assert extended and old[:3] == extended[:3] and old[4] == extended[4]
        estimates[k] = (old, extended)
    return trials, panels, estimates


def audit(more, trials, panels, estimates):
    targets = (
        archive(
            HERE,
            "more-withheld",
            "90f4d653f9752ff11f06193598be8d58bd5776b1a5e0830f74f3623120a0569f",
        )
        if more
        else archive(
            HERE,
            "withheld",
            "12e401651fa05e4c47df99cf590f7dc23264049e6189f8e31e30fe0de584133a",
        )
    )
    assert trials.keys() == targets.keys()
    for k, target in targets.items():
        exterior, row = panels[k]
        ports = {int(u): v for u, v in row["roster"].items()}
        raw = trials[k]["words"] | target["words"]
        grants = dict.fromkeys(TRIALS["C"]["BUYERS"], 7)
        grants[46] -= 1
        grants[14] += 1
        for v in map(int, k.split("/")[2].split("-")):
            grants[v] += 1
        assert not H & grants.keys()
        tape = S["settle"](
            ports,
            row["sink"],
            dict(
                words=raw,
                loss=target["loss"],
                opening={v: row["start"][v][2:] for v in raw},
            ),
            grants,
        )
        truth = {v: S["answer"](v, t, ports) for v, t in tape.items()}
        assert H == set(map(int, target["words"]))
        old, extended = estimates[k]
        marks = target["front"]["110"]
        for guess in (old, extended):
            if guess:
                assert exterior | guess[0] == truth
                assert min(guess[4]) > 0 and marks == [40 + x for x in guess[4]]
        if k.startswith("turn/"):
            ref = k.replace("turn/", "plain/")
            assert trials[ref] == trials[k] and marks == targets[ref]["front"]["110"]
            original = estimates[ref][1][0]
            assert {v for v in H if original[v] != truth[v]} == {79}
            changed = [
                (x, y) for x, y in zip(original[79], truth[79], strict=True) if x != y
            ]
            assert len(changed) == (4 if k == "turn/B/0-5" else 2)
            assert all(a[0] == b[0] == 1 for a, b in changed)


def bridge(panel):
    words, residents, hidden = D["prepare"](panel)
    g, enters, leaves = D["boundary"](words, residents, hidden)
    sources = [x for q in leaves.values() for x in q]
    for root in ORIGINS:
        assert enters.keys() - D["reachable"](g, [root, *sources]) == {(33, 105)}
    assert enters[33, 105] == [52]
    assert words[154][:3] == ((1, 117), (1, 117), (0, 117))
    assert sum(2 * i - 1 for i, _ in words[154]) == 1
    g, _, _ = D["boundary"](words, residents, hidden, True)
    assert (154, 2) in g[117, 5] and (117, 6) in g[154, 2]

    def distance(start, end):
        depth = {start: 0}
        todo = [start]
        for u in todo:
            for v in g.get(u, ()):
                if v not in depth:
                    todo.append(v)
                assert depth.setdefault(v, depth[u] + 1) == depth[u] + 1
        return depth[end]

    assert distance(ORIGINS[0], (117, 5)) == 172
    assert distance((117, 6), (33, 105)) == 130
    assert distance(ORIGINS[0], (33, 105)) == 304


def main():
    count = Counter()
    pilots = TRIALS["panels"]()
    for pa in pilots.values():
        prediction = decode(pa)
        assert prediction[2] == 59 and all(prediction[0][v] == pa[0][v] for v in H)
        count["pilot"] += sum(map(len, prediction[0].values()))
    assert count["pilot"] == 3556
    for more in (False, True):
        trials, panels, estimates = forecast(more)
        # Compare predictions only after all outside-only estimates are complete.
        audit(more, trials, panels, estimates)
        for k, (old, extended) in estimates.items():
            assert (old is None) == (
                k[6:] in ("B/14-29", "B/0-29")
                if k.startswith("plain/")
                else k == "turn/B/14-29"
            )
            if k.endswith("B/14-29"):
                bridge(panels[k])
            assert extended
            if k.startswith("turn/"):
                continue
            books, d, n, j, marks = extended
            size = sum(map(len, books.values()))
            assert 32 <= j <= 40 and len(marks) == 20
            assert marks[3] == (8 if "29" in k else 5)
            count[size, n] += 1
            count["entries"] += size
            count["reports"] += len(marks)
            count["base"] += int(old is not None)
        print(len(trials), "trials checked.")
    assert count == Counter(
        {
            "pilot": 3556,
            "base": 130,
            (254, 59): 105,
            (266, 63): 27,
            "entries": 33852,
            "reports": 2640,
        }
    )
    print(count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
