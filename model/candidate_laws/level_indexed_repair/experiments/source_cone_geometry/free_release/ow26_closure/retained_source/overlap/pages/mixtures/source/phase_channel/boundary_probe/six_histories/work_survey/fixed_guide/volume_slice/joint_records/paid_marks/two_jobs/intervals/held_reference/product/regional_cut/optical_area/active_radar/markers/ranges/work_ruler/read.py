"""Compare six purchased work lengths to paid-clock round trips on the same preparation."""

from fractions import Fraction as Q
from graphlib import TopologicalSorter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MARKERS = HERE.parents[1]
RADAR = run_path(str(HERE.parent / "read.py"))
SKY = run_path(str(MARKERS / "sky_survey/read.py"))
load = RADAR["load"]
EDGES = list(combinations(range(4), 2))
BOUNDS = dict(zip(EDGES, ((82, 84), (80, 82), (82, 84), (99, 102), (102, 105), (98, 101)), strict=True))
HELD = (2, "fresh", 1, 9, 3)
EXPECTED_SQUARED = {
    48: tuple(map(Q, ("11/16", "47/72", "49/72", "73/72", "77/72", "1"))),
    96: tuple(map(Q, ("197/288", "95/144", "11/16", "1", "155/144", "143/144"))),
}


def check_purchases(base):
    vertices = base["vertices"]
    sky = load(MARKERS / "sky.json.gz")
    change = Q(401, 400)
    for dose, expected in EXPECTED_SQUARED.items():
        data = load(MARKERS / f"sky_survey/range-{dose}.json.gz")
        assert data["samples"].keys() == base["samples"].keys() == sky["samples"].keys()
        vols, area2, count = set(), set(), 0
        for name, rows in data["samples"].items():
            assert set(rows) == {"2", "40", "43"}
            for gate, cut in rows.items():
                full = sky["samples"][name][f"{gate}/15"]
                assert all(full[h].startswith(raw) for h, raw in cut["prefix"].items())
                page = bytes.fromhex(cut["prefix"][str(vertices[2])])
                lands = [next(i for i, w in enumerate(page) if w % 8 >= 3 and (w // 8) & b)
                         for b in (2, 4, 8)]
                assert all(w % 8 >= 3 for w in page[max(lands):])
                vol, _, _, squared = SKY["survey"](cut, vertices, base["roster"], dose)
                purchased = tuple(squared[tuple(sorted((vertices[a], vertices[b])))] for a, b in EDGES)
                assert purchased == expected
                s, t, u = purchased[3:]
                area2.add((2 * (s*t + t*u + u*s) - s*s - t*t - u*u) / 16)
                vols.add(vol)
                count += 1
        assert count == 24 and len(vols) == len(area2) == 1
        for edge, squared in zip(EDGES, expected, strict=True):
            lo, hi = (Q(v, 100) for v in BOUNDS[edge])
            # Stretch both directions in the plane of LMR by change; scale its
            # normal by change^-2. These are exact singular-value bounds.
            assert lo*lo < squared / change**4 <= squared <= squared * change**2 < hi*hi
        print(f"{dose} grants: {count} cuts, work volume squared {vols.pop()}, LMR area squared {area2.pop()}")
    return change**2


def replay():
    base = load(MARKERS.parents[1] / "held.json.gz")
    marks = {mode: load(MARKERS / (mode + ".json.gz")) for mode in ("fresh", "notch")}
    witnesses = load(HERE / "charts.json.gz")
    assert len(base["samples"]) == 8 and witnesses.keys() == base["samples"].keys()
    area_factor = check_purchases(base)
    vertices = base["vertices"]
    mask = bytes(w & ~24 for w in range(256))
    totals = {"fresh": 0, "notch": 0}
    extensions = 0
    failures = set()
    for name, prep in base["samples"].items():
        raw = prep["zero"]
        parents = RADAR["history"](raw, base["roster"])
        order = list(TopologicalSorter(parents).static_order())
        baseline = {h: bytes.fromhex(s).translate(mask) for h, s in raw.items()}
        paths = [{} for _ in vertices]
        for mode, data in marks.items():
            assert data["vertices"] == vertices
            for tag, row in data["samples"][name].items():
                assert all(bytes.fromhex(s).translate(mask) == baseline[h] for h, s in row["words"].items())
                assert row["words"].keys() == baseline.keys()
                a, b, gate, dwell = map(int, tag.split("/"))
                ns = RADAR["nodes"](row, vertices[a], vertices[b], mode == "fresh")
                if None not in ns:
                    paths[a][mode, b, gate, dwell] = ns
                    totals[mode] += 1
        if name in RADAR["BAD"]:
            # Three equal endpoints. The old reply precedes the new at the
            # same mirror on the unchanged graph, even across distinct copies.
            fast = paths[HELD[0]]["fresh", 1, 9, 0]
            late = paths[HELD[0]].pop(HELD[1:])
            assert all(fast[i] == late[i] for i in (0, 1, 3))
            first, second = fast[2], late[2]
            assert first[0] == second[0] and first[1] < second[1]
            assert all((first[0], i-1) in parents[first[0], i] for i in range(first[1]+1, second[1]+1))
            failures.add(name)
        for a, (points, charts) in enumerate(zip(paths, witnesses[name], strict=True)):
            local = bytes.fromhex(raw[str(vertices[a])])
            ticks = {(vertices[a], i): Q(j) for j, i in enumerate(
                (i for i, w in enumerate(local, 1) if w % 8 >= 3), 1)}
            peers = [b for b in range(4) if b != a]
            assert {k[1] for k in points} == set(peers)
            free = sorted({n for shot in points.values() for n in shot} - ticks.keys())
            for bits, chart in zip(product((0, 1), repeat=3), charts, strict=True):
                den, nums = chart
                fixed = ticks | {n: Q(t, den) for n, t in zip(free, nums, strict=True)}
                length = {
                    b: Q(BOUNDS[tuple(sorted((a, b)))][bit], 100)
                    for b, bit in zip(peers, bits, strict=True)
                }
                for (_, b, _, _), nodes in points.items():
                    issue, land, reply, receive = (fixed[n] for n in nodes)
                    assert issue < land < reply < receive
                    assert RADAR["SCALES"][a] * (land-issue + receive-reply) == length[b]
                RADAR["check_extension"](parents, order, fixed)
                extensions += 1
    assert totals == {"fresh": 384, "notch": 184}
    assert failures == {"01/10 EE", "11/00 EE"} and extensions == 256
    print(f"{extensions} exact full-DAG extensions; 566 completed histories fit collectively outside two held controls.")
    print("Both measured tetrahedra fit all controls on 6 of 8 preparations; M→L on two preparations forbids a fixed length.")
    print(f"Within the same admitted box, a determinant-one distortion multiplies the LMR area by {area_factor}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    replay()
