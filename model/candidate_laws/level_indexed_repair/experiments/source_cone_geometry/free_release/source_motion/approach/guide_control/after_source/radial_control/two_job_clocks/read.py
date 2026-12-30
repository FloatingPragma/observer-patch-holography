"""Compare two-job probe histories using the local records of four paid clock motors."""

from bisect import bisect_left
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "clock_read.py"))["LAB"]
load = LAB["load"]


def records(panel, unclocked):
    chart = panel["roster"]
    result = []
    for mode, sources in panel["trials"].items():
        for occ, src in sources.items():
            old = unclocked["trials"][mode][occ]
            assert src["pulse"] == old["pulse"]
            for label, row in src["trials"].items():
                h, jobs = map(int, label.split("/"))
                ref = old["trials"][label]
                assert (
                    row["flight"] == ref["flight"] and row["closing"] == ref["closing"]
                )
                if jobs < 2:
                    assert row["next_service"] == ref["next_service"]
                    continue
                b = row["timing"]
                _, ts, order = LAB["OPT"]["books"](b["prior"], b["words"], chart)
                drivers = set(b["drivers"])
                motors = {u for u in ts if u[0] in drivers}
                path = LAB["OPT"]["ordinary"](h, ts, motors)
                assert set(ts) == motors | {u for u, v in path}
                assert [h] + [v[0] for u, v in path] == LAB["PARENT"]["RAY"]["path"](
                    h, ref["flight"], chart
                )
                marks = {}
                for sh, payer in b["clocks"].items():
                    site = int(sh)
                    marks[site] = sorted(
                        v for u, v in ts.items() if (u[0], v[0]) == (payer, site)
                    )
                for driver in drivers:
                    door = chart[str(driver)]["doors"][0]
                    marks[driver] = sorted(
                        u for u, v in ts.items() if (u[0], v[0]) == (driver, door)
                    )
                    for q in chart[str(driver)]["doors"]:
                        assert (
                            sum(u[0] == driver and v[0] == q for u, v in ts.items())
                            == 19
                        )
                assert all(len(ticks) == 19 for ticks in marks.values())
                nodes = (*path[-2], *path[-1])
                bins = tuple(bisect_left(marks[node[0]], node) for node in nodes)
                if mode == "ring" and h == 15:
                    assert bins == ((8, 7, 8, 8) if occ == "1" else (8, 8, 9, 8))
                    if occ == "0":
                        assert nodes[1][1] == 14 and nodes[2][1] == 16
                        assert [z[1] for z in marks[nodes[1][0]][7:10]] == [13, 15, 17]
                fixed = {
                    node: (site, i)
                    for site, ticks in marks.items()
                    for i, node in enumerate(ticks, 1)
                }
                if mode == "ring" and h == 15:
                    for event, name in zip(nodes, ("P", "Y", "turn", "O"), strict=True):
                        assert event not in fixed
                        fixed[event] = ((occ == "1", name), 0)
                result.append((order, fixed))
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for w, panel in load(HERE / "clocked.json.gz").items():
        books = records(panel, load(HERE.parent / "books192.json.gz")[w])
        run_path(str(HERE / "bounds.py"))["certify"](books)
