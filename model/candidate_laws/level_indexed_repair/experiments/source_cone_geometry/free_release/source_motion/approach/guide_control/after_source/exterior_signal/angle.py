"""Recover the two angular standards and C's direction at the actual capture cut."""

from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "timed_circuit/read.py"))
LOAD = LAB["load"]
RAY = LAB["PARENT"]["RAY"]


def check(archive, trials, width):
    chart = archive["roster"]
    box = trials["trials"]["ring"]
    records = archive["readings"]
    assert len(records) == (6 * len(box["requests"]))
    measured = {}
    for name, survey in records.items():
        arm, handle = name.split("/", 1)
        eid, mark = map(int, handle.split("/"))
        assert mark == 7 and arm != "silent"
        v, a, b, c = survey["members"]
        assert v == box["receiver"] and c == trials["ring"][0]
        assert chart[str(v)]["incoming"][:2] == [a, b]
        row = box["trials"][arm]["books"][handle]
        cut = bytes.fromhex(survey["book"])
        assert bytes.fromhex(row["prior"][str(v)] + row["words"][str(v)]).startswith(
            cut
        )
        assert len(cut) == sum(survey["local"][str(v)][1:])
        p = chart[str(v)]["incoming"][cut[-1] % 8 - 3]
        assert cut[-1] % 8 in (3, 4) and cut[-1] // 8 & 8
        events, tickets, _ = LAB["OPT"]["books"](row["prior"], row["words"], chart)
        retired = {u for u in tickets if u[0] == box["payer"]}
        retired.update((src, i) for _, src, q, i, j in row["retired"])
        retired.update((src, i) for src, q, i, j in row["request"])
        ray = LAB["OPT"]["ordinary"](eid, tickets, retired)
        assert ray[-1][0][0] == p and ray[-1][1] == (v, len(cut))
        assert survey["prices"] == row["closing_bids"] and not survey["blank"]
        columns = {}
        drains = {}
        for n, cols in survey["columns"].items():
            columns[n] = {}
            for h, books in cols.items():
                drains.setdefault(n, []).append(RAY["certify_column"](books, chart))
                columns[n][h] = {j: books.get(j, "") for j in survey["local"]}
        raw = {
            "local": survey["local"],
            "blank": {j: "" for j in survey["local"]},
            "columns": columns,
        }
        dist = RAY["CAL"](raw, survey["members"], chart)
        for n, ds in dist.items():

            def dot(u, w):
                return (ds[v, u] + ds[v, w] - ds[u, w]) / 2

            def angle(u, w):
                num = dot(u, w)
                den = ds[v, u] * ds[v, w]
                assert num * num < den
                return degrees(acos(float(num) / sqrt(float(den))))

            gram = [[dot(u, w) for w in (a, b, c)] for u in (a, b, c)]
            det = sum(
                gram[0][i]
                * (
                    gram[1][(i + 1) % 3] * gram[2][(i + 2) % 3]
                    - gram[1][(i + 2) % 3] * gram[2][(i + 1) % 3]
                )
                for i in range(3)
            )
            assert det > 0
            leaks = drains[str(n)]
            if width == "18" or n == 96:
                assert not any(leaks)
            elif n == 192:
                assert 0 < max(leaks) <= 12
            separation = angle(a, b)
            source_angle = angle(p, c)
            assert 74.6 < separation < 75.8
            measured[eid, n, arm] = (ds, separation, source_angle)

    for e0 in box["requests"]:
        eid = int(e0)
        for n in (96, 192):
            on = measured[eid, n, "on"]
            for present, history, control in (
                ("occupied", "on", "fill"),
                ("vacant", "drop", "off"),
            ):
                seen = measured[eid, n, history]
                unseen = measured[eid, n, control]
                assert seen[:2] == unseen[:2]
                if present == "occupied":
                    assert measured[eid, n, "refill"] == on
                    assert measured[eid, n, "quiet"] == unseen
                delta = seen[2] - unseen[2]
                if box["receiver"] % 1000000 == 788063:
                    assert -4.7 < delta < -4.3
                elif n == 192 and width == "18":
                    assert (delta > 0) == (present == "occupied")
                print(
                    width,
                    eid % 1000000,
                    n,
                    present,
                    "port separation and change of angle to C",
                    round(seen[1], 4),
                    round(delta, 4),
                )
    return measured


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name, survey_name in (("books", "survey"), ("second", "second-survey")):
        trials, surveys = (LOAD(HERE / (f + ".json.gz")) for f in (name, survey_name))
        out = {width: check(v, trials[width], width) for width, v in surveys.items()}
        assert all(
            out["14"][key] == entry for key, entry in out["18"].items() if key[1] == 96
        )
