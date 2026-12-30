"""Audit optical admissions separately from the downstream two-panel test."""

from collections import defaultdict
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))
METER = HERE.parents[3] / "energy/rest_pair/optical_x/mobile_meter"


def load(file):
    return json.loads(gzip.decompress(file.read_bytes()))


def contact(row, t, pages):
    u, v, d, r, issue, receipt = t
    assert row[str(u)][0][d] == v and 3 <= r < 6
    assert row[str(v)][1][r-3] == u and min(issue, receipt) > 0
    pages[str(u)] += bytes([d]).hex()
    pages[str(v)] += bytes([r]).hex()


def check_preparation(shot, origin):
    # Reconstruct the mounted settings from the priced fills and commissioning issues.
    prices = {int(k): list(pair) for k, pair in shot["initial"].items()}
    assert prices[origin] == [1, 0]
    pages = defaultdict(str)
    for act, item in shot["setup"]:
        if act == "fill":
            assert prices[item][0] == 0
            prices[item][0] = 1
        else:
            assert act == "turn" and item[0] != origin
            contact(shot["roster"], item, pages)
            u, _, d = item[:3]
            assert prices[u] == [1, d]
            prices[u][1] = (d + 1) % 3
    assert pages == shot["prep"]
    for u, pair in prices.items():
        assert pair == [1, shot["roster"][str(u)][2]]


def check_shot(data, key, shot, *, tail=None):
    switch, drive, mode = key.split("/")
    route = data["routes"][switch]
    origin = route[0]
    check_preparation(shot, origin)
    admitted = switch if mode == "pass" else mode if mode in ("A", "B") else None
    expected = list(zip(route, route[1:]))
    if mode == "vacant":
        expected = []
    elif mode != "pass":
        expected.pop()
    if admitted:
        payer = data["routes"][admitted][-1]
        for t in shot["tickets"][len(expected):]:
            assert payer in data["ring"]
            expected.append((payer, t[1]))
            payer = t[1]
        assert payer in data["rim"]

    graph = shot["roster"]
    apparatus = {**data, "roster": graph}
    assert shot["starts"][str(origin)] == [0, 1]
    dates = {int(u): list(pair) for u, pair in shot["starts"].items()}
    flight = defaultdict(str)
    last = defaultdict(str)
    for (u, v), t in zip(expected, shot["tickets"], strict=True):
        assert t[:2] == [u, v]
        contact(graph, t, flight)
        dates[u][0] += 1
        dates[v][1] += 1
        assert t[4:] == [dates[u][0], dates[v][1]]
        if u in data["ring"]:
            contact(graph, t, last)
        else:
            assert graph[str(u)][2] == t[2]
    assert flight == shot["flight"]

    # Remove only the already verified approach. At the ring the intercepted
    # replacement and the direct admission each fund exactly one question.
    books = defaultdict(str)
    expanded = "drives" in shot
    drives = shot["drives"] if expanded else [[shot["cost"], shot["command"], shot["ready"]]]
    stages = [shot["first"]]
    for cost, command, ready in drives:
        stages.extend((command, ready))
    stages.extend((last, shot["final"]))
    if expanded:
        stages.extend((shot["shifted"], shot["extra"]))
    for stage in stages:
        for u, word in stage.items():
            books[u] += word
    if expanded:
        costs = [row[0] for row in drives]
        assert costs == [10, 1, 16, 12][:len(drive)]
        case = dict(books=books, costs=costs, collected=0)
        script = [*drive, [] if not admitted else [data["ring"].index(data["routes"][admitted][-1])]]
        surveys, exits = LAB["audit"](apparatus, case, script, extended=True)
        for i, stage in enumerate([shot["first"]] + [row[2] for row in drives]):
            for panel in (0, 1):
                assert LAB["detect"](apparatus, stage, panel) == [[0, 1, 2, 4, 3][i]]
        return surveys[-2:], exits
    assert shot["cost"] == 10
    case = dict(books=books, costs=[10, 1] if admitted else [10], collected=0)
    script = [drive, admitted or []]
    if tail is not None:
        letters, continuation = tail
        for c, (cost, wave, panel) in zip(letters, continuation["steps"], strict=True):
            for batch in (wave, panel):
                for u, word in batch.items():
                    books[u] += word
            script.append(c)
            case["costs"].append(cost)
        case["purchase"] = continuation["purchase"]
        return LAB["audit"](apparatus, case, script)
    result = LAB["audit"](apparatus, case, script)
    target = {"A": 2, "B": 3, None: 1}[admitted]
    assert result == [0, 1, target]
    # The actual prediction consumes only the final six marked intervals.
    for panel in (0, 1):
        assert LAB["detect"](apparatus, shot["final"], panel) == [target]


def main():
    data = load(HERE / "flights.json.gz")
    old = load(METER / "books.json.gz")
    assert set(data["data"]) == {"5/1", "5/-1", "6/1", "6/-1"}
    assert tuple(data["ring"][i] for i in (2, 5)) == (32670721, 33360896)
    for name, run in data["data"].items():
        sense = name.split("/")[1]
        assert run["source"] == old[f"{sense}/4"]["source"]
        assert run["source"]["start"] == 1940
        assert run["source"]["last"][-1] == data["routes"]["A"][0] == data["routes"]["B"][0]
        shots = run["shots"]
        assert len(shots) == 20
        for switch, drive in product("AB", repeat=2):
            prefix = f"{switch}/{drive}/"
            actual = shots[prefix + "pass"]
            for mode in ("pass", "A", "B", "vacant", "catch"):
                key = prefix + mode
                shot = shots[key]
                check_shot(data, key, shot)
                for k in ("initial", "prep", "first", "command", "ready", "starts", "roster"):
                    assert actual[k] == shot[k]
            assert actual["final"] == shots[prefix + switch]["final"]
            assert actual["flight"] != shots[prefix + switch]["flight"]
            assert shots[prefix + "catch"]["final"] == shots[prefix + "vacant"]["final"]
    print("Both late panels, 80 shots. The independent inlet witness detects replacement.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
