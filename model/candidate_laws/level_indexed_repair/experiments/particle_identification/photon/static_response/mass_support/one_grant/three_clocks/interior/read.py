"""Recover the dynamic three-receiver response from bilateral books and local clocks."""

from collections import Counter
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SINGLE = run_path(str(HERE.parents[1] / "read.py"))
OUTLETS = (5, 0, 1)
SOURCES = (2, 3, 2, 4, 3, 3, 3, 3)
REMOTE = (2, 3, 4)
PERIOD = 16


def inspect(level):
    with gzip.open(HERE / f"level{level}.json.gz") as f:
        data = json.load(f)
    with gzip.open(HERE.parents[1] / f"level{level}.json.gz") as f:
        old = json.load(f)
    assert data["names"][:12] == old["names"][:12]
    opening = SINGLE["roots"]()
    ordered = {h: j for j, h in enumerate(opening)}
    old_books = [SINGLE["book"](b, old["chart"], old["ticks"])[0] for b in old["books"]]

    @cache
    def original(h, source):
        index = old["runs"]["science-first"][6 * ordered[h] + source]
        return SINGLE["strand"](old_books[index], h, source)

    chart = data["chart"]

    @cache
    def page(u, index):
        sent, got = Counter(), Counter()
        science, dates, motor_sequence = [], [], []
        ticks = 0
        for word in bytes.fromhex(data["pages"][index]):
            assert word < 6
            outgoing = word < 3
            v = chart[u][0 if outgoing else 1][word % 3]
            assert v is not None
            if outgoing:
                sent[u, v] += 1
            else:
                got[v, u] += 1
            if u < 12 and v < 12:
                science.append((outgoing, v))
            if u - 6 in OUTLETS:
                assert not outgoing
                if v == 12 + OUTLETS.index(u - 6):
                    ticks += 1
                else:
                    assert v == u - 6 and ticks >= 1
                    dates.append(ticks - 1)
            if 12 <= u < 15:
                assert outgoing
                motor_sequence.append(v)
        if motor_sequence:
            j = u - 12
            assert len(set(motor_sequence[:3])) == 3
            assert motor_sequence[0] == 6 + OUTLETS[j]
            assert motor_sequence == motor_sequence[:3] * (len(motor_sequence) // 3)
        return sent, got, science, dates, ticks, len(motor_sequence)

    def read_book(ids, slots, rates):
        paid, received = Counter(), Counter()
        observations, dates = [], {}
        for u, idx in enumerate(ids):
            sent, got, science, hits, ticks, issues = page(u, idx)
            paid.update(sent)
            received.update(got)
            if u < 12:
                observations.append(science)
            if u - 6 in OUTLETS:
                r = rates[OUTLETS.index(u - 6)]
                assert ticks == 1 + slots * PERIOD * r
                assert all(t % r == 0 for t in hits)
                dates[u - 6] = [t // r for t in hits]
            if 12 <= u < 15:
                assert issues == 3 * (1 + slots * PERIOD * rates[u - 12])
        assert paid == received
        return observations, dates

    all_scores = {}
    for protocol, rates in (("equal", (1, 1, 1)), ("unequal", (3, 1, 2))):
        runs = data["runs"][protocol]
        no_science, no_dates = read_book(runs["blank"], len(SOURCES), rates)
        assert not any(no_science) and not any(no_dates.values())
        for s, ids in zip(OUTLETS, runs["direct"], strict=True):
            science, hits = read_book(ids, 1, rates)
            assert hits[s] == [1] and sum(map(len, hits.values())) == 1
            assert science[s] == [(True, s + 6)] and science[s + 6] == [(False, s)]
        for shifted, tag in ((False, "normal"), (True, "shifted")):
            periods = [Counter() for _ in SOURCES]
            groups = [[Counter() for _ in range(3)] for _ in SOURCES]
            sizes = [Counter() for _ in SOURCES]
            for h, ids in zip(opening, runs[tag], strict=True):
                science, dates = read_book(ids, len(SOURCES), rates)
                predicted = [[] for _ in range(12)]
                table = {u: [] for u in OUTLETS}
                first_jobs = []
                for n, s in enumerate(SOURCES):
                    # An independently recorded launch at station 0 quotes its
                    # first payee on this opening, including continued openings.
                    _, central_quote = original(h, 0)
                    door = (5, 1, 6).index(central_quote[1])
                    sizes[n][door] += 1
                    first_jobs.append(door)
                    h, path = original(h, s)
                    for u, v in zip(path, path[1:]):
                        predicted[u].append((True, v))
                        predicted[v].append((False, u))
                    hit = path[-1] - 6
                    if hit in table:
                        t = PERIOD * n + int(shifted and s == 3) + len(path) - 1
                        table[hit].append(t)
                assert predicted == science and table == dates
                # Actual receiver dates, including their measured launch delay.
                for hit, clock in dates.items():
                    for t in clock:
                        n, offset = divmod(t, PERIOD)
                        assert 0 <= n < len(SOURCES) and offset > 0
                        periods[n][hit, offset] += 1
                        groups[n][first_jobs[n]][hit, offset] += 1
            for s in REMOTE:
                copies = [
                    panel
                    for panel, src in zip(periods, SOURCES, strict=True)
                    if src == s
                ]
                assert all(panel == copies[0] for panel in copies)
            for n, s in enumerate(SOURCES):
                assert sizes[n] == {0: 144, 1: 88, 2: 88}
                left, right, exterior = groups[n]
                for t in range(PERIOD + 1):
                    assert left[0, t] == right[5, t] == 0
                    assert exterior[0, t] == exterior[5, t - 1] + exterior[1, t - 1]
                assert groups[n] == groups[SOURCES.index(s)]
            all_scores[protocol, tag] = periods, groups
    assert all_scores["equal", "normal"] == all_scores["unequal", "normal"]
    assert all_scores["equal", "shifted"] == all_scores["unequal", "shifted"]
    return all_scores["equal", "normal"], all_scores["equal", "shifted"]


def gain(panel, site, phase):
    return sum(n * phase**t for (j, t), n in panel.items() if j == site)


def determinant(matrix):
    a, b, c = matrix
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def main():
    measured = inspect(202)
    assert measured == inspect(1)
    (plain, groups), (shifted, _) = measured
    profiles = [plain[SOURCES.index(s)] for s in REMOTE]
    dc = [[gain(panel, j, 1) for panel in profiles] for j in OUTLETS]
    at_i = [[gain(panel, j, 1j) for panel in profiles] for j in OUTLETS]
    assert dc == [[16, 24, 56], [24, 16, 24], [56, 24, 16]]
    assert at_i == [[8, 0, -6], [-20j, 8, 0], [-54, -20j, 8]]
    assert determinant(dc) == 0 and determinant(at_i) == 320
    subgroups = [
        [[gain(groups[SOURCES.index(s)][k], j, 1j) for s in REMOTE] for j in OUTLETS]
        for k in range(3)
    ]
    assert all(determinant(a) == 0 for a in subgroups)
    for k, expected in enumerate((96, 264, -124)):
        merged = [[at_i[i][j] - subgroups[k][i][j] for j in range(3)] for i in range(3)]
        assert determinant(merged) == expected
    # Sum the nine absolute cofactors to bound a simultaneous entry perturbation.
    cofactor_sum = 0
    for i in range(3):
        for j in range(3):
            (a, b), (c, d) = [
                [v for col, v in enumerate(row) if col != j]
                for k, row in enumerate(at_i)
                if k != i
            ]
            cofactor_sum += abs(a * d - b * c)
    assert cofactor_sum == 1028
    held = [row.copy() for row in at_i]
    held[0][2] = -16
    assert determinant(held) == 0 and at_i[0][2] == -6
    assert [sum(gain(x, j, 1j) for x in shifted) for j in OUTLETS] == [10, 0, 0]
    assert [sum(gain(x, j, 1j) for x in plain) for j in OUTLETS] == [
        10,
        40 - 40j,
        -100 - 100j,
    ]
    print(
        "All three door classes restore a local relation at every occupied arrival time."
    )
    print(
        "Static and quarter-cycle three-receiver determinants:",
        determinant(dc),
        determinant(at_i),
    )
    print(
        "The other eight quarter-cycle readings predict −16 under a scalar local equation. The held value is −6."
    )
    print(
        "One interval of delay at source 3: signed responses (10, 0, 0) on the continuing eight-release train."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
