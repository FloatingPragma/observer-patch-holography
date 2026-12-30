"""Date Y receipts by O's real two-way tickets, without fitting either transit."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "return_pilot/read.py"))
load, books, ordinary = LAB["load"], LAB["OPT"]["books"], LAB["OPT"]["ordinary"]
ASKS = (14, 22, 86, 94)


def spans(panel, stage, chart, pattern, control):
    c, p, y, f, o = stage["members"]
    drivers = set(stage["drivers"])
    k = stage["clocks"][str(o)]
    row = stage["runs"][pattern + "/" + control]
    events, tickets, order = books(row["prior"], row["words"], chart)
    source_bids = []
    for leg in row["bids"]:
        costs = []
        for home, attempts in zip((25, c), leg, strict=True):
            assert all(not a for a in attempts[:-1])
            _, pair, _ = books({h: "" for h in attempts[-1]}, attempts[-1], chart)
            ((u, z),) = pair.items()
            assert u[0] == home and z[0] in chart[str(home)]["doors"]
            costs.append(len(attempts) - 1)
        source_bids.append(costs)
    assert source_bids[0] == source_bids[1] and source_bids[0][0] == 2

    def heard(site):
        return sorted(n for n, w in events.items() if n[0] == site and w % 8 >= 3)

    def link(d, h):
        return sorted((u, z) for u, z in tickets.items() if (u[0], z[0]) == (d, h))

    k_marks = [z for u, z in link(k, o)]
    f_marks = [z for u, z in link(f, y)]
    assert len(k_marks) == len(f_marks) == 153
    total_o = heard(o)
    total_y = heard(y)
    req = link(o, y)
    pilot = {u for u in tickets if u[0] in drivers}
    for d in drivers:
        n = [u for u in pilot if u[0] == d]
        assert len(n) == (
            408 if d == o and pattern == "233" else 306 if d == o else 459
        )
    ypay = sorted(u for u in tickets if u[0] == y)
    sci = ordinary(15, tickets, pilot | set(ypay[1:]))
    assert sci[-1][0] == ypay[0] and sci[-1][1][0] == row["landed"]
    assert set(tickets) == pilot | set(ypay[1:]) | {u for u, z in sci}
    prices = row["jobs"]
    assert [m for m, j in prices] == list(ASKS)
    answers = {}
    for mark in ASKS:
        sent, arr = req[mark - 1]
        assert sent in order[arr]
        slot = [u for u in ypay[1:] if arr < u < req[mark][1]]
        assert all(tickets[u][0] in (p, f, o) for u in slot)
        backs = [u for u in slot if tickets[u][0] == o]
        if mark == 86 and control == "stop86":
            assert not backs
            continue
        (reply,) = backs
        end = tickets[reply]
        assert arr[0] == reply[0] and arr[1] < reply[1] and reply in order[end]
        assert sent[0] == end[0] and sent[1] < end[1]
        # Exactly the reply is the next all-incoming credit at O after this issue.
        so, ro = [bisect_right(total_o, z) for z in (sent, end)]
        assert total_o[so] == end and ro == so + 1
        ks, kr = [bisect_right(k_marks, z) for z in (sent, end)]
        assert ks == kr and sent not in k_marks and end not in k_marks
        answers[mark] = dict(
            oc=so, k=ks, y=bisect_right(total_y, arr), f=bisect_right(f_marks, arr)
        )
    return answers, source_bids[0], sci, events


def compare(data):
    chart = data["roster"]
    results = {}
    for guide, arms in data["trials"].items():
        for occ, stage in arms.items():
            for pattern, expected in (("233", 81), ("222", 108)):
                got, prices, path, ev = spans(data, stage, chart, pattern, "full")
                missing, p2, c2, e2 = spans(data, stage, chart, pattern, "stop86")
                assert prices == p2 == [2, 2 - int(occ)]
                assert (
                    stage["runs"][pattern + "/full"]["jobs"]
                    == stage["runs"][pattern + "/stop86"]["jobs"]
                )
                assert path == c2 and all(ev[u] == e2[u] for pair in path for u in pair)
                assert set(missing) == {14, 22, 94}
                for m, withheld in missing.items():
                    assert all(
                        withheld[k] == got[m][k]
                        if k != "oc"
                        else withheld[k] == got[m][k] - int(m == 94)
                        for k in got[m]
                    )
                for i, j in ((14, 86), (22, 94), (14, 22), (86, 94), (14, 94)):
                    a, b = got[i], got[j]
                    d = {k: b[k] - a[k] for k in a}
                    span = (j - i) * expected // 72
                    assert d == dict(
                        oc=span + sum(i <= z < j for z in ASKS),
                        k=span,
                        f=span,
                        y=span + j - i,
                    )
                    # For strict-prefix counting, both ends at O surround Y at the
                    # same K count. For continuous graduation each is in one bin.
                    independent = (F(d["y"], span + 1), F(d["y"], span - 1))
                    results[guide, occ, pattern, i, j] = (
                        d["oc"],
                        span,
                        d["y"],
                        independent,
                    )
    for guide in data["trials"]:
        for occ in ("0", "1"):
            for i, j in ((14, 86), (22, 94), (14, 94)):
                a = results[guide, occ, "233", i, j]
                b = results[guide, occ, "222", i, j]
                assert a[3][0] > b[3][1]
                assert a[:3] == results[guide, str(1 - int(occ)), "233", i, j][:3]
                assert b[:3] == results[guide, str(1 - int(occ)), "222", i, j][:3]
    return results


def audit_delay(prompt, held):
    chart = prompt["roster"]
    assert chart == held["roster"]
    for guide, arms in held["trials"].items():
        for occ, stage in arms.items():
            c, p, y, f, o = stage["members"]
            k = stage["clocks"][str(o)]
            ref = prompt["trials"][guide][occ]
            assert all(
                stage[name] == ref[name] for name in ("clocks", "members", "drivers")
            )
            for tag, late in stage["runs"].items():
                orig = ref["runs"][tag.replace("late86", "full")]
                assert all(
                    orig[name] == late[name]
                    for name in ("landed", "prior", "bids", "jobs")
                )
                snapshots = []
                for row in (orig, late):
                    event, ticks, order = books(row["prior"], row["words"], chart)

                    def pair(a, b):
                        return sorted(
                            (u, z) for u, z in ticks.items() if (u[0], z[0]) == (a, b)
                        )

                    req = pair(o, y)
                    fm = [z for u, z in pair(f, y)]
                    km = [z for u, z in pair(k, o)]
                    outs = sorted(u for u in ticks if u[0] == y)
                    hist = Counter((u[0], z[0], event[u]) for u, z in ticks.items())
                    endpoints = []
                    for i, (q, next_q) in enumerate(
                        zip(ASKS, (22, 86, 94, 95), strict=True)
                    ):
                        sent, arr = req[q - 1]
                        jobs = [u for u in outs if arr < u < req[next_q - 1][1]]
                        replies = [(u, ticks[u]) for u in jobs if ticks[u][0] == o]
                        ((u, z),) = replies
                        assert (
                            sent in order[arr]
                            and u in order[z]
                            and arr < u
                            and sent < z
                        )
                        if q == 86:
                            assert len(jobs) == 3 and u == jobs[-1]
                            offsets = [
                                bisect_right(fm, j) - bisect_right(fm, arr)
                                for j in jobs
                            ]
                            assert offsets == ([0, 5, 5] if row is late else [0, 0, 0])
                        endpoints.append(
                            (
                                bisect_right(km, sent),
                                bisect_right(km, z),
                                bisect_right(fm, arr),
                            )
                        )
                    snapshots.append((hist, endpoints))
                (h, first), (hh, second) = snapshots
                assert h == hh
                for q, (s, r, y0), (s1, r1, y1) in zip(
                    ASKS, first, second, strict=True
                ):
                    assert s == r == s1 and y0 == y1 and r1 - r == (5 if q == 86 else 0)
                basis = first[2][0] - first[0][0]
                assert [second[2][0] - second[0][1], second[2][1] - second[0][0]] == [
                    basis,
                    basis + 5,
                ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    archive = load(HERE / "books.json.gz")
    assert (
        set(archive) == {"14", "18"}
        and archive["14"]["trials"] == archive["18"]["trials"]
    )
    delayed = load(HERE / "late.json.gz")
    assert (
        set(delayed) == {"14", "18"}
        and delayed["14"]["trials"] == delayed["18"]["trials"]
    )
    for width in ("14", "18"):
        audit_delay(archive[width], delayed[width])
    panels = [compare(archive[s]) for s in ("14", "18")]
    assert panels[0] == panels[1]
    for key, val in panels[0].items():
        if key[:2] == ("ring", "1") and key[3:] == (14, 86):
            print(
                key,
                "O total ticks, K ticks, Y total ticks, continuous Y/K interval:",
                val,
            )
    print(
        "All two-way causal brackets, both source holdings, stopped replies and sensitivity controls verified."
    )
