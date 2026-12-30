"""Pair every receipt, validate registration and use the full local-and-transfer order."""

from bisect import bisect_left
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "read.py"))
load, books = LAB["LOAD"], LAB["OPT"]["books"]
path = run_path(str(HERE.parent / "read.py"))["path"]


def ancestry(node, order):
    seen = set()
    pending = list(order[node])
    while pending:
        step = pending.pop()
        if step not in seen:
            seen.add(step)
            pending.extend(order[step])
    return seen


def registered(box):
    rig = box["trials"]["ring"]
    assert box["trials"]["bypass"] == {}
    ring, chart = box["ring"], box["roster"]
    c, r, a, h, v, k, b = ring[:7]
    route = path(rig["prior"], rig["reference"], chart, c)
    assert [c] + [j[0] for _, j in route] == ring
    assert [
        chart[str(site)]["incoming"].index(u[0])
        for u, (site, _) in route
        if site in (v, k)
    ] == [0, 1]
    last = {s: rig["prior"][s] + suffix for s, suffix in rig["reference"].items()}
    for job in rig["jobs"]:
        route = path(job["prior"], job["words"], chart, job["payer"])
        assert len(route) == 1 and route[0][1][0] == job["catch"]
        for s, suffix in job["words"].items():
            assert last.get(s, job["prior"][s]) == job["prior"][s]
            last[s] = job["prior"][s] + suffix
    return last


def tickets_and_marks(rig, chart, base, row):
    for s, word in row["prior"].items():
        assert base.get(s, word) == word
    event, tickets, order = books(row["prior"], row["words"], chart)
    motors = {int(p): q for p, q in rig["motors"].items()}
    motor_set = set(motors.values())
    pulse = {u: j for u, j in tickets.items() if u[0] not in motor_set}
    marks = {p: [] for p in motors}
    for p, driver in motors.items():
        paid = [j for u, j in tickets.items() if u[0] == driver]
        assert len(paid) == 54
        assert all(
            sum(j[0] == q for j in paid) == 18 for q in chart[str(driver)]["doors"]
        )
        marks[p] = sorted(j for j in paid if j[0] == p)
    for peer, p, j in row["caught"]:
        assert (p, j) in [z for u, z in pulse.items() if u[0] == peer]
    return event, pulse, order, marks


def check_fork(box):
    ring, chart = box["ring"], box["roster"]
    c, r, a, h, v, k, b = ring[:7]
    rig = box["trials"]["ring"]
    base = registered(box)
    panel = rig["rows"]
    arms = {
        "both",
        "one",
        "catch_short",
        "catch_long",
        "quiet",
        "vacant",
        "replacement",
    }
    assert set(panel) == {
        f"{trigger}/{bit}/{arm}" for trigger in (3, 7) for bit in (0, 1) for arm in arms
    }
    for key, row in panel.items():
        m, x, arm = key.split("/")
        trigger, bit = int(m), int(x)
        event, pulse, order, marks = tickets_and_marks(rig, chart, base, row)
        paths = []
        if arm not in ("quiet", "vacant"):
            paths.append((c, r))
            paths.extend([(r, b)] + ([] if arm == "catch_short" else [(b, k)]))
            if arm != "one":
                paths.append((r, a))
                if arm != "catch_long":
                    paths.extend([(a, h), (h, v)])
        pairs = {(u[0], j[0]): (u, j) for u, j in pulse.items()}
        assert len(pulse) == len(pairs) == len(paths) and set(paths) == set(pairs)
        if not paths:
            assert not row["caught"]
            continue
        assert all(
            event[n] // 8 & 8 == 8 * bit for pair in pairs.values() for n in pair
        )
        launch, first = pairs[c, r]
        assert bisect_left(marks[c], launch) == trigger
        assert all(
            first in ancestry(z, order) for q, (_, z) in pairs.items() if q != (c, r)
        )
        if (r, a) in pairs:
            assert pairs[r, b][0][1] < pairs[r, a][0][1]
        observed = {}
        for src, site in ((b, k), (h, v)):
            if (src, site) in pairs:
                _, n = pairs[src, site]
                observed[site] = n
                expected = trigger + (2 if site == k else 1)
                port = chart[str(site)]["incoming"].index(src)
                assert bisect_left(marks[site], n) == expected and port == (
                    2 if site == k else 0
                )
                assert [src, site, n[1]] in row["caught"]
                if bit:
                    other = panel[f"{trigger}/0/{arm}"]
                    stop = 2 * (n[1] - 1 - len(row["prior"][str(site)]) // 2)
                    assert row["prior"][str(site)] == other["prior"][str(site)]
                    assert (
                        row["words"][str(site)][:stop]
                        == other["words"][str(site)][:stop]
                    )
        if len(observed) == 2:
            nv, nk = observed[v], observed[k]
            assert nv not in ancestry(nk, order) and nk not in ancestry(nv, order)
        full = panel[f"{trigger}/{bit}/both"]
        if arm == "replacement":
            assert row == full
        if arm in ("catch_short", "catch_long", "one"):
            site = v if arm == "catch_short" else k
            assert (row["prior"][str(site)], row["words"][str(site)]) == (
                full["prior"][str(site)],
                full["words"][str(site)],
            )
    return rig


def relocation(forkbox, solo, opening):
    c, r, a, h, v, k, b = solo["ring"][:7]
    chart = solo["roster"]
    rig = solo["trials"]["ring"]
    start = registered(solo)
    alt = opening["trials"]["ring"]
    assert start == registered(opening) == registered(forkbox)
    assert all(
        chart == w["roster"] and solo["ring"] == w["ring"] for w in (opening, forkbox)
    )
    assert all(
        rig[name] == w["trials"]["ring"][name]
        for name in ("jobs", "motors", "reference", "prior")
        for w in (opening, forkbox)
    )
    assert len(rig["rows"]) == 12 and len(alt["rows"]) == 2
    for bit in (0, 1):
        for source in (c, r):
            for budget in (0, 1, 2):
                row = rig["rows"][f"{source}/{budget}/{bit}"]
                event, pulse, order, marks = tickets_and_marks(rig, chart, start, row)
                expected = []
                if budget:
                    if source == c:
                        expected.append((c, r))
                    expected.extend([(r, b), (b, k)])
                    if budget == 2:
                        expected.extend(
                            [(c, 2)] if source == c else [(r, a), (a, h), (h, v)]
                        )
                assert sorted((u[0], z[0]) for u, z in pulse.items()) == sorted(
                    expected
                )
                assert all((event[z] // 8 & 8) == 8 * bit for z in pulse.values())
                arrivals = [
                    (u[0], z[0], z[1]) for u, z in pulse.items() if z[0] in (v, k, 2)
                ]
                assert sorted(map(tuple, row["caught"])) == sorted(arrivals)
                for u, z in pulse.items():
                    if z[0] in (v, k):
                        assert bisect_left(marks[z[0]], z) == (1 if z[0] == v else 2)
        source_run = alt["rows"][f"{c}/1/{bit}"]
        moved = rig["rows"][f"{r}/2/{bit}"]
        event, pulse, order, marks = tickets_and_marks(alt, chart, start, source_run)
        assert all((event[z] // 8 & 8) == 8 * bit for z in pulse.values())
        by = {(u[0], z[0]): (u, z) for u, z in pulse.items()}
        assert len(pulse) == 6 and set(by) == {
            (c, r),
            (r, b),
            (b, k),
            (r, a),
            (a, h),
            (h, v),
        }
        nv, nk = by[h, v][1], by[b, k][1]
        root = by[c, r][0]
        assert root in ancestry(nv, order) & ancestry(nk, order)
        assert nv not in ancestry(nk, order) and nk not in ancestry(nv, order)
        assert bisect_left(marks[v], nv) == 1 and bisect_left(marks[k], nk) == 2
        for site in (v, k, c, r):
            home = str(site)
            assert source_run["prior"].get(home) == moved["prior"].get(home)
            same = source_run["words"].get(home) == moved["words"].get(home)
            assert same == (site in (v, k))
        assert source_run["prior"] == moved["prior"]
        assert set(source_run["words"]) == set(moved["words"])
        assert len(source_run["words"]) == 16
        differing = {
            int(s)
            for s, word in source_run["words"].items()
            if word != moved["words"][s]
        }
        assert differing == {c, r}
        assert all(len(moved["words"][str(site)]) == 2 * 19 for site in (v, k))
        assert sorted(source_run["caught"]) == sorted(moved["caught"])


def main():
    fork, solo, opening = [
        load(HERE / file)
        for file in ("branches.json.gz", "launch.json.gz", "opening.json.gz")
    ]
    for archive in (fork, solo, opening):
        assert set(archive) == {"14", "18"}
        assert archive["14"]["trials"] == archive["18"]["trials"]
    for w in ("14", "18"):
        check_fork(fork[w])
        relocation(fork[w], solo[w], opening[w])
        print(
            "collar",
            w,
            "C marks 3/7: V on port 0 after 4/8, K on port 2 after 5/9; both carry the chosen bit.",
        )
        print(
            "Opening C versus relocated R: V and K's entire books agree for either bit; C and R's each differ."
        )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 1:
        raise SystemExit("Use python -IBS read.py with assertions enabled.")
    main()
