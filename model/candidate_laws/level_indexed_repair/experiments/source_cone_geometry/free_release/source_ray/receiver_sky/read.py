"""Reconstruct actual arrival ports, the three paid ranges and two-clock marked returns."""

from itertools import combinations
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
load = OLD["M"]["load"]
TRIANGLE = (10, 15, 101)


def survey(case, chart):
    local = case["local"]
    cuts = {}
    drains = {}
    for n, columns in case["columns"].items():
        drains[int(n)] = sum(OLD["certify_column"](w, chart) for w in columns.values())
        cuts[n] = {
            h: {k: words.get(k, "") for k in local} for h, words in columns.items()
        }
    qs = OLD["CAL"](
        {"local": local, "columns": cuts, "blank": dict.fromkeys(local, "")},
        list(TRIANGLE),
        chart,
    )
    return {
        n: tuple(q[i, j] for i, j in combinations(TRIANGLE, 2)) for n, q in qs.items()
    }, drains


def angle(edges):
    a, b, c = edges
    assert min(a, b, c) > 0 and (a + b - c) ** 2 < 4 * a * b
    return degrees(acos(float(a + b - c) / (2 * sqrt(float(a * b)))))


def events(words, home, chart, opening):
    """Return port, payload and both after-event local counters, in local order."""
    credit, debit = opening
    out = []
    for word in bytes.fromhex(words.get(str(home), "")):
        tag, op = divmod(word, 8)
        inc = op >= 3
        credit += inc
        debit += not inc
        v = chart[str(home)]["incoming" if inc else "doors"][op % 3]
        out.append((inc, tag, v, credit, debit))
    return out


class Echo(NamedTuple):
    returning_from: int
    heard_from: int
    direct: bool
    caller_receipts: int
    target_receipts: int
    caller_issues: int
    target_issues: int


def echo(case, chart, label, shot):
    caller, target, _, _ = map(int, label.split("/"))
    words = shot["words"]
    OLD["certify_column"](words, chart)
    local = events(words, caller, chart, case["local"][str(caller)][1:])
    remote = events(words, target, chart, case["local"][str(target)][1:])

    def first(seq, inc, bit):
        return next((e for e in seq if e[0] == inc and e[1] & bit), None)

    start = first(local, False, 8)
    heard = first(remote, True, 8)
    reply = first(remote, False, 16)
    end = first(local, True, 16)
    if heard:
        arm_credit, arm_debit = shot["heard"]
        assert arm_credit >= heard[3] and arm_debit == heard[4]
        assert all(
            e[0]
            for e in remote[remote.index(heard) :]
            if e[3] <= arm_credit and e[4] <= arm_debit
        )
    else:
        assert shot["heard"] is None
    assert shot["returned"] == bool(end)
    if not end:
        return
    assert all((start, heard, reply))
    direct = heard[2] == caller and end[2] == target
    if direct:

        def paired_issue(receive, target_book, sender_book, to):
            from_station = receive[2]
            ordinal = sum(
                e[0] and e[2] == from_station
                for e in target_book[: target_book.index(receive) + 1]
            )
            item = [e for e in sender_book if not e[0] and e[2] == to][ordinal - 1]
            assert item[1] == receive[1]
            return item

        start = paired_issue(heard, remote, local, target)
        reply = paired_issue(end, local, remote, caller)
        assert reply[3] >= heard[3] and reply[4] > heard[4]
    received_time = end[3] - start[3]
    wait_receipts = reply[3] - heard[3]
    local_issues, wait_issues = end[4] - start[4], reply[4] - heard[4]
    return Echo(
        end[2],
        heard[2],
        direct,
        received_time,
        wait_receipts,
        local_issues,
        wait_issues,
    )


def incoming(case, chart, sources, emitter):
    path = OLD["path"](emitter, case["rays"][str(emitter)], chart)
    for step, (u, v) in enumerate(zip(path, path[1:]), 1):
        if v in sources:
            break
        if v == 10:
            return u, step


def clock_checks(rows, case, sources, mode):
    # On the 10/15 contact, a single choice of equal receipt periods gives
    # the same round-trip span after deducting the measured target wait.
    for label, value in rows.items():
        h, t, _, _ = map(int, label.split("/"))
        assert value is not None
        if {h, t} == {10, 15}:
            assert value.direct and value.caller_receipts - value.target_receipts == 1
        elif {h, t} == {15, 101}:
            assert not value.direct
    # Exact direct-leg observations on the enroled one-contact baseline. Each
    # tuple counts caller receipts, target wait receipts, caller issues, target wait issues.
    reference = {
        "10/101/6/0": (2, 0, 0, 1),
        "101/10/6/2": (1, 0, 2, 3),
        "101/10/6/0": (2, 3, 6, 3) if mode == "bare" else (3, 3, 7, 3),
        "101/10/12/0": (2, 3, 8, 3) if mode == "bare" else (3, 3, 8, 3),
    }
    for label, counts in reference.items():
        reading = rows[label]
        shot = case["radar"][label]
        assert reading.direct and reading[3:] == counts
        assert shot["closing_bids"] == case["opening_bids"]
        assert set(sources).isdisjoint(map(int, shot["words"]))

    if mode == "loaded":
        # In [a,b,c,d] = [receipt10,issue10,receipt101,issue101] units,
        # each vector below evaluates to the same putative return time L.
        def linear(label):
            h = int(label.split("/")[0])
            q, r, k, j = rows[label][3:]
            return (q, k, -r, -j) if h == 10 else (-r, -j, q, k)

        vectors = [linear(key) for key in reference]
        assert vectors == [(2, 0, 0, -1), (0, -3, 1, 2), (-3, -3, 3, 7), (-3, -3, 3, 8)]
        # Last two equations force d=0. The second then forces c=2a+3b.
        # Substitution in the third gives a+6b=0, excluding positive L.
        assert [a - c for a, c in zip(vectors[-1], vectors[-2])] == [0, 0, 0, 1]


def cos_squared(edges):
    a, b, c = edges
    assert a + b > c
    return (a + b - c) ** 2 / (4 * a * b)


def analyze(panel, width, parent, training):
    chart, trials = panel["roster"], panel["trials"]
    sources = panel["sources"]
    reach = {10}
    for _ in range(5):
        reach |= {v for h in reach for v in chart[str(h)]["doors"] if v is not None}
    excluded = set(sources) | set(map(int, training["arms"]["C3"]["shots"]))
    excluded |= set(map(int, parent["trials"]["C3"]["formation"]))
    excluded |= set(map(int, parent["trials"]["C3"]["continuation"]["rays"]))
    held = reach - excluded
    assert len(held) == 17
    for arm in trials:
        assert trials[arm]["formation"] == parent["trials"][arm]["formation"]
        assert trials[arm]["opening_bids"] == parent["trials"][arm]["opening_bids"]
        assert not trials[arm]["formation"].get("10")
    for mode in ("bare", "loaded"):
        rows = {arm: t["continuation"][mode] for arm, t in trials.items()}
        ranges, reports = {}, {}
        for arm, case in rows.items():
            assert (
                set(case["held"]) == held
                and case["opening_bids"] == trials[arm]["opening_bids"]
            )
            ranges[arm], drains = survey(case, chart)
            assert drains == {
                48: 0,
                96: 0,
                192: (13 if mode == "bare" else 19) if width == "14" else 0,
            }
            reports[arm] = {
                s: echo(case, chart, s, v) for s, v in case["radar"].items()
            }
            assert len(reports[arm]) == 24
            clock_checks(reports[arm], case, sources, mode)
            science = case["rays"]
            assert set(map(int, science)) == held | {15, 101, 8, 27}
            for h in (15, 101, 8, 27):
                old = parent["trials"][arm]["continuation"]["rays"][str(h)]
                if mode == "loaded":
                    assert old == science[str(h)]
            assert sum(bool(science[str(h)]) for h in held) == 3
        assert reports["blank"] == reports["direct"] == reports["C3"]
        common = {}
        for h in (*sorted(held), 15, 101, 8, 27):
            for case in rows.values():
                OLD["certify_column"](case["rays"][str(h)], chart)
            measured = [
                incoming(rows[a], chart, sources, h) for a in ("C3", "blank", "direct")
            ]
            if all(measured):
                assert len(set(measured)) == 1
                common[h] = measured[0]
        expect = {15: (15, 1), 101: (101, 1)}
        if mode == "loaded":
            expect.update({8: (15, 8), 27: (101, 5), 115: (101, 3)})
            for case in rows.values():
                path = OLD["path"](115, case["rays"]["115"], chart)
                assert path[:4] == [115, 124, 101, 10]
            # A larger acute angle has a smaller squared cosine.
            assert cos_squared(ranges["C3"][48]) > cos_squared(ranges["blank"][48])
            assert cos_squared(ranges["C3"][96]) < cos_squared(ranges["blank"][96])
        assert common == expect
        print(
            width,
            mode,
            "common new first arrivals",
            {h: v for h, v in common.items() if h in held},
        )
        for arm, q in ranges.items():
            print(
                arm,
                "degrees at N=48,96,192",
                [round(angle(q[n]), 5) for n in (48, 96, 192)],
            )
        print(
            "24 marked returns per arm; 10/15 same net receipt span on eight settings."
        )


def main():
    raw = load(HERE / "books.json.gz")
    previous = load(HERE.parent / "transparent.json.gz")
    motion = OLD["M"]
    training = load(motion["HERE"] / "books.json.gz")
    for arm in ("C3", "blank", "direct"):
        for mode in ("bare", "loaded"):
            a, b = [raw[w]["trials"][arm]["continuation"][mode] for w in ("14", "18")]
            assert {k: v for k, v in a.items() if k != "columns"} == {
                k: v for k, v in b.items() if k != "columns"
            }
            assert all(a["columns"][str(n)] == b["columns"][str(n)] for n in (48, 96))
    for w, panel in raw.items():
        analyze(panel, w, previous[w], training[w])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
