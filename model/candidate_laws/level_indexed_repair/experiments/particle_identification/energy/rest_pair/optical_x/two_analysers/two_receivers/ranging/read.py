"""Recover each echo and its two local event dates without a service counter."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPTICS = run_path(str(HERE.parents[1] / "read.py"))
X, L, R, A = 32676889, 32676876, 32676866, 32676894
MOTOR = {X: A, L: 32670739, R: 32676871}


def decode(chart, pages, priority):
    events, issues, receipts = {}, defaultdict(list), defaultdict(list)
    for label, encoded in pages.items():
        u = int(label)
        ports, slots = chart[label]
        if u == X and priority in ("first", "last"):
            peers = [v for v in slots if v != A]
            slots = [A, *peers] if priority == "first" else [*peers, A]
        clock = 0
        entries = []
        previous = None
        for word in bytes.fromhex(encoded):
            ink, code = divmod(word, 8)
            assert code < 6
            issue = code < 3
            v = ports[code] if issue else slots[code - 3]
            if issue:
                if previous is not None:
                    assert code == (previous + 1) % 3
                previous = code
                issues[u, v].append(ink)
            else:
                receipts[v, u].append(ink)
            entries.append((issue, v, clock))
            if not issue and v == MOTOR.get(u):
                clock += 1
        events[u] = entries
    assert dict(issues) == dict(receipts)
    return events, dict(issues)


def measurements(chart, run, priority, arm, wait):
    log, edges = decode(chart, run["pages"], priority)
    motors = set(MOTOR.values())
    funding = {int(u): n for u, n in run["funding"].items()}
    assert funding == {A: 36, MOTOR[L]: 36, MOTOR[R]: 37}
    retired = Counter({(u, v): n for u, v, n in run["retired"]})
    assert len(retired) == len(run["retired"])
    expect = {}
    for m in motors:
        outs = [edges[m, v] for v in chart[str(m)][0]]
        assert len(outs[0]) == len(outs[1]) == len(outs[2]) > 0
        assert len(outs[0]) <= 12
        for v in chart[str(m)][0]:
            expect[m, v] = len(edges[m, v])
    if arm == "dark":
        assert not run["actions"] and set(edges) == set(expect) and retired == expect
        assert len(edges[A, X]) == 8
        return None
    arm_site = {"left": L, "right": R}.get(arm)
    tags = ["launch", "hold", "release"] if arm_site is not None else ["launch"]
    assert [x[0] for x in run["actions"]] == tags
    for op, u, pos, date in run["actions"]:
        prefix = log[u][:pos]
        assert sum(not out and v == MOTOR[u] for out, v, _ in prefix) == date
        if op == "launch":
            assert u == X and date == 1 and all(not out for out, _, _ in prefix)
        else:
            assert (
                u == arm_site
                and len([1 for out, v, _ in prefix if not out and v == X]) == 1
            )
            assert not any(out for out, _, _ in prefix)
    assert [v for out, v, _ in log[X] if out] == chart[str(X)][0] == [L, A, R]
    assert all(edges[X, v] == [1] for v in (L, A, R))
    expect[X, A] = 1
    if arm_site is not None:
        _, u, _, release = run["actions"][-1]
        (receipt,) = (clock for out, v, clock in log[u] if not out and v == X)
        assert release - receipt == wait

    result = {}
    science = {(X, v) for v in (L, A, R)}
    for u in (L, R):
        (early,) = (n for out, v, n in log[u] if not out and v == X)
        peer = MOTOR[L] if arm == "uncommissioned" and u == L else X
        (late,) = (n for out, v, n in log[u] if out and v == peer)
        assert edges[u, peer] == [1]
        expect[u, peer] = 1
        science.add((u, peer))
        elapsed = None
        if peer == X:
            (returned,) = (n for out, v, n in log[X] if not out and v == u)
            (launch,) = (n for out, v, n in log[X] if out and v == u)
            elapsed = returned - launch
        else:
            assert not any(not out and v == u for out, v, _ in log[X])
        result[u] = (late - early, elapsed)
    assert retired == expect
    assert set(edges) == {(m, v) for m in motors for v in chart[str(m)][0]} | science
    return result


def check():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        records = json.load(f)
    old = OPTICS["load"](HERE.parents[1] / "books.json.gz")
    assert set(records) == {"1", "-1"}
    results = []
    for sense, data in records.items():
        chart = data["chart"]
        assert data["work"] == old[f"{sense}/1"]["rows"]["0/0"]["work"]
        for pages in data["work"]:
            OPTICS["scatter"](old[f"{sense}/1"]["chart"], pages)
        for u, (ports, slots) in chart.items():
            assert list(ports) == list(OPTICS["GRID"]["peers"](int(u)))
            assert slots == OPTICS["GRID"]["inbound"](int(u))
        _, commissions = decode(chart, data["commission"], "native")
        assert commissions == {(L, v): [0] for v in chart[str(L)][0][:2]}
        output = {}
        for key, run in data["runs"].items():
            priority, arm, wait = key.split("/")
            output[key] = measurements(chart, run, priority, arm, int(wait))
        expected = {f"{p}/prompt/0" for p in ("native", "first", "last")}
        expected |= {
            f"{p}/{arm}/{date}"
            for p in ("native", "first", "last")
            for arm in ("left", "right")
            for date in (1, 2, 4)
        }
        assert set(output) == expected | {"native/dark/0", "native/uncommissioned/0"}
        for p in ("native", "first", "last"):
            for arm, u, other in (("left", L, R), ("right", R, L)):
                early, late, hold = [output[f"{p}/{arm}/{n}"] for n in (1, 2, 4)]
                x, y = early[u]
                dx, dy = late[u][0] - x, late[u][1] - y
                gain = Fraction(dy, dx)
                # Graded without admitting either held reading to training.
                remote = x + 3 * dx
                prediction = y + gain * (remote - x)
                assert hold[u] == (remote, prediction)
                assert (
                    early[other]
                    == late[other]
                    == hold[other]
                    == output[f"{p}/prompt/0"][other]
                )
                print(
                    sense,
                    p,
                    arm,
                    "one, two, four (reflector, X):",
                    (x, y),
                    late[u],
                    hold[u],
                    "other:",
                    hold[other],
                    "gain",
                    gain,
                )
        results.append(output)
    assert results[0] == results[1]
    return results[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    output = check()
    for k in (
        "native/prompt/0",
        "first/prompt/0",
        "last/prompt/0",
        "native/uncommissioned/0",
    ):
        print(k, output[k])
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "caught-two-reflector-echo" and deck["rows"] == [
        "OW-03",
        "OW-20",
        "OW-30",
    ]
    assert all((HERE / frame["evidence"]).is_file() for frame in deck["frames"])
    values = [[x["value"] for x in f["values"]] for f in deck["frames"]]
    assert values[0] == ["2", "8"]
    held = output["native/left/4"][L]
    assert values[1] == [
        f"{held[0]} ticks",
        str(held[1] - output["native/prompt/0"][L][1]),
        "12 / 12",
    ]
    for j, mode in enumerate(("prompt/0", "left/4")):
        native, first = [output[f"{p}/{mode}"][L][1] for p in ("native", "first")]
        assert values[2][j] == f"{native} → {first}"
