"""Check independent pilot marks, signed routes and the held pause response."""

from bisect import bisect_left
from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE.parent / "read.py"))
load, books = PREV["load"], PREV["books"]


def read_train(rig, chart, key, after, extra):
    row = rig["rows"][key]
    state, spacing, start, on = key.split("/")
    spacing, start, on = int(spacing), int(start), int(on)
    e, v = rig["emitter"], rig["receiver"]
    de, dv = rig["motors"]
    near = set(rig["near"])
    events, tickets, order = books(row["prior"], row["words"], chart)
    marks = {}
    expected = [start + j * spacing + (extra if j >= after else 0) for j in range(40)]
    turns = expected[-1] + 12
    for motor, site in ((de, e), (dv, v)):
        paid = [z for u, z in tickets.items() if u[0] == motor]
        assert len(paid) == 3 * turns
        assert all(
            sum(z[0] == which for z in paid) == turns
            for which in chart[str(motor)]["doors"]
        )
        marks[site] = sorted(z for z in paid if z[0] == site)
    assert [(e, j) for j in row["admissions"]] == [marks[e][n - 1] for n in expected]
    queue = defaultdict(list)
    for u, z in sorted(tickets.items(), reverse=True):
        if u[0] not in (de, dv):
            queue[u[0]].append((u, z))
    if not on:
        assert not row["captures"] and not queue
        return {}, []
    assert len(row["captures"]) == 40
    heard = {}
    traces = []
    for i, (j, stop) in enumerate(
        zip(row["admissions"], row["captures"], strict=True), 1
    ):
        addr = e
        prior = (e, j)
        flight = []
        while addr not in near:
            issue, receipt = queue[addr].pop()
            assert (
                issue[0] == prior[0] and issue[1] > prior[1] and issue in order[receipt]
            )
            if not flight:
                source_mark = bisect_left(marks[e], issue)
                assert source_mark == expected[i - 1]
            flight.append((issue[0], receipt[0], events[issue], events[receipt]))
            prior = receipt
            addr = receipt[0]
        assert prior == tuple(stop)
        traces.append(flight)
        if addr == v:
            assert chart[str(v)]["incoming"].index(flight[-1][0]) == 2
            heard[i] = (source_mark, bisect_left(marks[v], prior))
    assert not any(queue.values()) and list(heard) == [2, 17, 28, 39]
    return heard, traces


def compare(width, pause_data, reference, after, extra):
    orig, rig = reference["trials"]["ring"], pause_data["trials"]["ring"]
    assert pause_data["trials"]["bypass"] == reference["trials"]["bypass"] == {}
    assert pause_data["roster"] == reference["roster"]
    assert orig.keys() == rig.keys() and all(
        orig[f] == rig[f] for f in orig if f != "rows"
    )
    assert orig["rows"].keys() == rig["rows"].keys()
    for key, row in rig["rows"].items():
        baseline = orig["rows"][key]
        assert row["prior"] == baseline["prior"] and row["prices"] == baseline["prices"]
        old, paths = read_train(orig, reference["roster"], key, 0, 0)
        new, shifted = read_train(rig, pause_data["roster"], key, after, extra)
        assert (
            paths == shifted
        )  # Every flight's ordered sequence including mask on both ends.
        assert set(old) == set(new)
        if not new:
            continue
        for i in new:
            delta = extra if i > after else 0
            assert new[i] == tuple(m + delta for m in old[i])
        pairs = [(2, 17), (17, 28), (28, 39)]
        for i, j in pairs:
            before = [late - early for early, late in zip(old[i], old[j], strict=True)]
            now = [late - early for early, late in zip(new[i], new[j], strict=True)]
            change = [x - y for x, y in zip(now, before, strict=True)]
            assert change == [extra if i <= after < j else 0] * 2
        if key in ("drive/12/3/1", "quiet/12/3/1"):
            i, j = next((i, j) for i, j in pairs if i <= after < j)
            print(
                width,
                key,
                "hold",
                extra,
                "spans",
                PREV["interval"](old[i], old[j]),
                "to",
                PREV["interval"](new[i], new[j]),
            )


def main():
    archive = load(HERE / "books.json.gz")
    base = load(HERE.parent / "books.json.gz")
    assert set(archive) == {
        f"{w}/{after}/{ticks}"
        for w in (14, 18)
        for after, ticks in ((11, 97), (23, 53))
    }
    for after, extra in ((11, 97), (23, 53)):
        cases = [archive[f"{w}/{after}/{extra}"] for w in ("14", "18")]
        assert cases[0]["trials"] == cases[1]["trials"]
        for width, row in zip(("14", "18"), cases, strict=True):
            compare(width, row, base[width], after, extra)
    print(
        "Every held crossed span shifted by exactly the inserted local marks; every uncrossed span and every signed science transfer reproduced."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
