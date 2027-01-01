"""Two independent local clocks, five payments and no assumption on waiting times."""

from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
F = R["F"]
DIGEST = "4d2af8ad2023a616025817add94fcbbe8cb7eed07e8d5bd571fb98323b919c17"


def extend(row, addition, ref, roster, sink):
    # Remove just the old reference from 20. Join on ordinary journal versions.
    paths = [F["R"]["route"](ref, w, roster, sink)[0] for w in addition["words"]]
    assert len(paths) == 2 and all(p[0] == ref for p in paths)
    joined = {}
    for k, extra in addition["extra"].items():
        book = row["journals"][k]
        start = len(book) - len(bytes.fromhex(row["words"][2].get(k, "")))
        cut = 0
        for w in addition["words"]:
            raw = bytes.fromhex(w.get(k, ""))
            if int(k) == ref:
                assert raw and raw[0] < 3
            for i in range(len(raw)):
                grant = int(k) == ref and i == 0
                assert extra[cut].get("grantsSincePrevious", []) == (
                    [1] if grant else []
                )
                cut += 1
        assert cut == len(extra)
        joined[k] = book[:start] + extra
    assert joined.keys() == {str(ref), "7", "18"}
    new = dict(
        journals=joined,
        cuts={k: row["cuts"][k] for k in joined},
        marks={},
        words=row["words"][:2] + addition["words"],
    )
    R["check_journals"](new, roster)
    return new, paths


def received(row, h, credit):
    (ev,) = [
        e
        for e in R["journal"](row, h)
        if e["kind"] == "credit" and R["tick"](e) == credit
    ]
    return ev


def contact(row, h, i, n, j):
    # The two copies of the ticket prove that receipt i of h precedes receipt j of k.
    k = 18 if h == 7 else 7
    a = received(row, h, i)
    b = received(row, k, j)
    (sent,) = [e for e in R["journal"](row, h) if e.get("contact") == b["contact"]]
    assert sent["kind"] == "debit" and sent["contact"][2] == n
    assert a["owner"] == b["peer"] and b["owner"] == sent["peer"]
    assert R["tick"](sent) == i and a["version"] < sent["version"]


def offsets(row, h, start, credit):
    i = credit - start
    events = received(row, h, credit)["version"] - received(row, h, start)["version"]
    return i, events - 2 * i


def earlier(row):
    # Five comparisons in the common past, independent of either intervention.
    for args in (
        (18, 94, 32, 131),
        (7, 132, 50, 95),
        (18, 97, 33, 133),
        (7, 135, 51, 98),
        (18, 100, 34, 136),
    ):
        contact(row, *args)
    assert [offsets(row, 7, 131, i) for i in (131, 132, 133, 135, 136)] == [
        (0, 0),
        (1, 1),
        (2, 1),
        (4, 1),
        (5, 1),
    ]
    assert [offsets(row, 18, 94, i) for i in (94, 95, 96, 98, 99)] == [
        (0, 0),
        (1, 0),
        (2, 0),
        (4, 0),
        (5, 0),
    ]


def certificate(row):
    for args in (
        (7, 132, 50, 95),
        (18, 103, 35, 140),
        (7, 141, 54, 104),
        (18, 106, 36, 142),
        (7, 144, 55, 107),
    ):
        contact(row, *args)
    # On the five pairs the normalized clock arguments of 7 are i + alpha*d,
    # where d counts excess issues. At 18 the arguments are simply j.
    x = [offsets(row, 7, 132, i) for i in (132, 140, 141, 142, 144)]
    y = [offsets(row, 18, 95, i) for i in (95, 103, 104, 106, 107)]
    assert x == [(0, 0), (8, 2), (9, 3), (10, 3), (12, 3)]
    assert y == [(0, 0), (8, 0), (9, 0), (11, 0), (12, 0)]
    # Compare Y at 4*(i+a*d)/(4+a) instead of j. After clearing the
    # denominator all slacks are affine, so endpoints certify ALL weights.
    for a in (0, 1):
        t = [4 * (i + a * d) for i, d in x]
        assert (
            all(left < right for left, right in pairwise(t))
            and t[0] == 0
            and t[-1] == 12 * (4 + a)
        )
        slack = [
            s * (p - (4 + a) * j)
            for p, (j, _), s in zip(t, y, (1, -1, 1, -1, 1), strict=True)
        ]
        assert slack == [0, 0, 3 * a, 4 - a, 0]


def control(paths, prior, row, marks):
    # A possible translation for the serial purchases only. Every flight takes
    # one unit, all waits start at one. Add slack after each receipt at 18.
    legs = [edge for path in paths for edge in pairwise(path)]
    hits = [i for i, (_, v) in enumerate(legs) if v == 18]
    period = 2 * len(legs)
    waits = [1] * len(legs)
    for i, j in pairwise(hits):
        waits[i + 1] += period - 2 * (j - i)
    times = {u: {} for u in (7, 18)}
    credit = {u: prior["opening"][str(u)][2] for u in times}
    t = 0
    reports = {"7": [], "18": []}
    # Pass the latest witnessed credit only along matched payments.
    known = {int(u): {7: 0, 18: 0} for u in prior["roster"]}
    for u in times:
        known[u][u] = credit[u]
    for w, (u, v) in zip(waits, legs, strict=True):
        assert w > 0
        t += w + 1
        if v in known:
            for h in times:
                known[v][h] = max(known[v][h], known[u][h])
        if v in times:
            credit[v] += 1
            times[v][credit[v]] = t
            known[v][v] = credit[v]
            if credit[v] > {7: 140, 18: 103}[v]:
                reports[str(v)].append(known[v][18 if v == 7 else 7])
    assert reports == marks
    for u in times:
        assert credit[u] == R["tick"](R["journal"](row, u)[-1])
    x, y = times[7], times[18]
    assert min(y) <= 94 and min(x) <= 131
    assert all(b - a == period for a, b in pairwise(y.values()))
    a = x[141] - x[140]
    b = x[142] - x[141]
    return a, b, x[max(x)] - x[141]


def verify(data, routes):
    raw = decompress((HERE / "third.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    extra = json.loads(raw)
    prior = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    trains = F["R"]["load"](F["OLD"] / "books.json.gz")["pairs"]
    assert data.keys() == extra.keys() == prior.keys() and len(data) == 3
    for label, panel in data.items():
        opening = prior[label]
        roster = {int(k): v for k, v in opening["roster"].items()}
        sink = opening["sink"]
        train = [
            F["R"]["route"](shot["grant"][0], shot["books"], roster, sink)[0]
            for shot in trains[label]["train"]["shots"][:40]
        ]
        assert len(train) == 40 and len(extra[label]) == 4
        complete = []
        for d in (33, 52):
            key = f"21-{d}-1"
            earlier(panel[key])
            for ref in (7, 33):
                new = extra[label][f"{d}/{ref}"]
                row, paths = extend(panel[key], new, ref, roster, sink)
                assert [p.count(18) for p in paths] == (
                    [1, 0] if (d, ref) == (33, 7) else [0, 1]
                )
                j = {(33, 7): 143, (52, 7): 142}.get((d, ref), 144)
                assert R["ticket"](row, 7, 55) == (j, 107)
                contact(row, 7, 139, 53, 103)
                contact(row, 18, 103, 35, 140)
                contact(row, 7, 141, 54, 104 if d == 33 else 106)
                contact(row, 18, 106, 36, 142)
                contact(row, 7, j, 55, 107)
                # Independently registered offsets. Only actual predecessors
                # are used. Never infer order from a missing report.
                marks = new["marks"]
                assert marks["18"][:-1] == ([141] * 3 if d == 33 else [140, 140, 141])
                assert marks["18"][-1] == j
                assert marks["7"] == [103 if d == 33 else 105] + [106] * (
                    len(marks["7"]) - 1
                )
                assert len(marks["7"]) == (2 if (d, ref) == (52, 7) else 4)
                a, b, tail = control(
                    train + routes[label][key][:2] + paths, opening, row, marks
                )
                if d == 33:
                    assert 2 * a < b
                else:
                    assert tail < 2 * a
                if ref == 33:
                    complete.append(R["journal"](row, 7))
                    if d == 33:
                        certificate(row)
        assert complete[0] == complete[1]
        print(label, "both follow-ups, common 7 through 144, two four-crossing tests")


def check():
    R["main"](verify)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
