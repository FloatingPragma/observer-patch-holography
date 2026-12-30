"""Date the native circuit, its individual contacts and the following releases."""

from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
CLOCK = run_path(
    str(HERE.parents[4] / "source_ray/receiver_sky/later/matched_route/read.py")
)
OPT = CLOCK["OPT"]
COUNT = run_path(
    str(HERE.parents[4] / "source_ray/receiver_sky/later/matched_route/counts/read.py")
)
load = PARENT["load"]


def timed(book, chart, stations, start, expected, phase, trigger):
    events, tickets, order = OPT["books"](book["prior"], book["words"], chart)
    motors = {u for u in tickets if u[0] in stations.values()}
    path = OPT["ordinary"](start, tickets, motors)
    assert [start] + [v[0] for _, v in path] == expected
    for (_, arrival), (issue, _) in zip(path, path[1:]):
        assert arrival[0] == issue[0] and arrival[1] < issue[1]
    assert all(events[u] // 8 & 8 for u, v in path)
    marks = {}
    fixed = {}
    for h, payer in stations.items():
        for target in chart[str(payer)]["doors"]:
            group = sorted(
                v for u, v in tickets.items() if u[0] == payer and v[0] == target
            )
            assert len(group) == 14
            if target == h:
                marks[h] = group
        fixed.update({node: F(n) for n, node in enumerate(marks[h], 1)})
    stamps = {}
    for i, (u, v) in enumerate(path):
        t = F(trigger) + phase + i * F(17, 32)
        fixed[u], fixed[v] = t, t + F(1, 4)
        for k in (u, v):
            if k[0] in marks:
                n = bisect_left(marks[k[0]], k)
                assert 0 < n < len(marks[k[0]])
                stamps[k] = n
    assert CLOCK["admit_times"](fixed, order)
    if len(stations) == 2 and len(path) > 1:
        endpoints = path[0][1], path[-1][0]
        _, lower, upper = COUNT["solve"](order, marks[start], *endpoints)
        assert lower == 0 and upper == stamps[path[-1][1]] - stamps[path[0][0]]
    return path, stamps, events


def check(box, remote, old):
    chart, ring = box["roster"], box["ring"]
    c, r = ring[:2]
    for mode, group in box["trials"].items():
        circuit = ring if mode == "ring" else [c, r, c]
        e = group["emitter"] if remote else c
        shots = group["books"] if remote else group
        for name, row in shots.items():
            pair = name.split("/")
            m, arm = int(pair[-2]), pair[-1]
            if remote:
                de, dc = group["clocks"]
                clocks = {e: de, c: dc}
                expected = (
                    [e, *circuit, e]
                    if arm == "occupied"
                    else ([e] if arm == "withheld" else [e, c])
                )
            else:
                clocks = {c: int(pair[0])}
                expected = circuit if arm == "occupied" else [c]
            flight, bins, events = timed(
                row, chart, clocks, e, expected, F(23, 32) if remote else F(3, 8), m
            )
            for snap in ("opening_bids", "closing_bids"):
                assert [len(q) - 1 for q in row[snap]] == [
                    2,
                    2 if arm == "vacant" else 1,
                ]
            if arm == "occupied":
                # Compare both ends of every circuit transfer with the unclocked launch.
                nodes = defaultdict(list)
                for u, v in flight[1:-1] if remote else flight:
                    for site, ver in (u, v):
                        nodes[str(site)].append((ver, events[site, ver]))
                circuit_word = {
                    h: bytes(raw for _, raw in sorted(group)).hex()
                    for h, group in nodes.items()
                }
                original_word = old["trials"][mode]["sources"]["1"]["exposures"][
                    "source mark"
                ]["source_word"]
                assert circuit_word == original_word
                sent, received = flight[0][0], flight[-1][1]
                extra = 3 if mode == "ring" else 0
                assert (bins[sent], bins[received]) == (
                    m,
                    m + (2 if remote else 1) + extra,
                )
                if remote:
                    assert [
                        bins[node]
                        for node in (
                            flight[0][1],
                            flight[1][0],
                            flight[-2][1],
                            flight[-1][0],
                        )
                    ] == [m, m + 1, m + 2 + extra, m + 2 + extra]
            if remote:
                for key, word in row["probes"].items():
                    h = int(key)
                    path = PARENT["M"]["flight"](h, word, chart)
                    original = old["trials"][mode]["sources"][
                        str(int(arm == "occupied"))
                    ]["exposures"]["source mark"]["beams"][key]["words"]
                    registered = PARENT["RAY"]["path"](h, original, chart)
                    assert path[: len(registered)] == registered
                    if mode == "ring" and arm == "occupied":
                        assert registered[-3] == registered[-1]


def main():
    reference = load(HERE.parent / "books.json.gz")
    for is_remote, archive in ((False, "books.json.gz"), (True, "remote.json.gz")):
        boxes = load(HERE / archive)
        assert boxes["14"]["trials"] == boxes["18"]["trials"]
        for width, box in boxes.items():
            check(box, is_remote, reference[width])
    print(
        "Two and eight source transfers cross 1 and 4 marks at C. Four and ten cross 2 and 5 at E."
    )
    print(
        "Equal periods, 1/4 period per flight and 9/32 at each relay fit the recorded exchange."
    )
    print(
        "All three following free releases retain their registered route through the measured forks."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
