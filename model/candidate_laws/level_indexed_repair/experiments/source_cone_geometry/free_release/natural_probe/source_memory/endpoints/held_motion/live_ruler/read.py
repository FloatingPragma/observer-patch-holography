"""Read the source assay, matched range purchases, free trajectories and echoes."""

from fractions import Fraction as F
from itertools import combinations
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "read.py"))
LAB, load = PREVIOUS["LAB"], PREVIOUS["load"]


def count(words, sites, chart, sink):
    page = {int(h): bytes.fromhex(r) for h, r in words.items()}
    assert all(b % 8 < 6 for data in page.values() for b in data)
    debit = {}
    for u in sites:
        word = page.get(u, b"")
        debit[u] = sum(b % 8 < 3 for b in word)
        for port, v in enumerate(chart[u][0]):
            if v == sink:
                continue
            peer = page.get(v, b"")
            back = chart[v][1].index(u) + 3
            assert bytes(b // 8 for b in word if b % 8 == port) == bytes(
                b // 8 for b in peer if b % 8 == back
            )
        for slot, v in enumerate(chart[u][1]):
            if v not in chart:
                continue
            peer = page.get(v, b"")
            back = chart[v][0].index(u)
            assert bytes(b // 8 for b in word if b % 8 == slot + 3) == bytes(
                b // 8 for b in peer if b % 8 == back
            )
    return debit


def table(cut, sites, chart, sink, dose):
    b = cut["books"]
    blank = count(b["zero"], sites, chart, sink)
    cols = {u: count(b[f"{u}/{dose}"], sites, chart, sink) for u in sites}

    def response(u, v):
        return cols[u][v] - blank[v]

    ds = {
        (u, v): F(
            response(u, u) + response(v, v) - response(u, v) - response(v, u), 3 * dose
        )
        for u in sites
        for v in sites
    }
    assert all((val > 0 if i != j else val == 0) for (i, j), val in ds.items())
    return ds


def gram_check(ds, sites):
    o, *rest = sites

    def gram(u, v):
        return (ds[o, u] + ds[o, v] - ds[u, v]) / 2

    # Up to four distinct sites. Sylvester's criterion certifies that the
    # measured lengths have the Euclidean realization used for the projection.
    for a, b in combinations(rest, 2):
        assert gram(a, a) * gram(b, b) > gram(a, b) ** 2
    if len(rest) == 3:
        a, b, c = rest
        A, B, C = (gram(h, h) for h in rest)
        x, y, z = gram(a, b), gram(a, c), gram(b, c)
        assert A * B * C + 2 * x * y * z - A * z * z - B * y * y - C * x * x > 0


def analyse(level, dose):
    source = load(HERE.parents[2] / "late.json.gz")[str(level)]
    native = load(HERE.parent / "books.json.gz")[str(level)]
    samples = load(HERE / f"level-{level}.json.gz")
    amounts = load(HERE.parents[1] / "amounts.json.gz")[str(level)]
    chart = {int(h): c for h, c in source["chart"].items()}
    d, sink = source["target"], source["sink"]
    inf = PREVIOUS["INVERSE"]
    r = inf["R"]
    edges, weights = r["constants"](
        chart, sink, load(HERE.parents[1] / "scores.json.gz")[str(level)]
    )
    answer = {}
    for key, launchers in samples.items():
        if key == "primed":
            alt = load(HERE.parents[1] / "controls.json.gz")["1"]["runs"]["56"]
            before, after = (LAB["survey"](s, chart, sink) for s in alt["surveys"])
            sig = r["survey_score"](edges, weights, before, after, ())
            assert r["matching_pairs"](chart, weights, [sig]) == {(source["source"], d)}
            previous = native["control"]
        else:
            caller, amount = map(int, key.split("/"))
            arm = next(
                a
                for a in amounts["trials"]
                if (a["caller"], a["count"]) == (caller, amount)
            )
            before, after = (LAB["survey"](s, chart, sink) for s in arm["surveys"])
            sig = r["survey_score"](edges, weights, before, after, ())
            (actual,) = inf["hypotheses"](sig, chart, weights, 3)
            assert actual == inf["truth"](
                arm["clearance"], caller, amount, d, chart, sink
            )
            previous = native["records"][key]
        for label, case in launchers.items():
            q = int(label)
            prior = previous[label]
            path, _ = LAB["flight"](prior["words"], q, chart, sink)
            pos = [q] + [v for _, _, v in path]
            sites = case["sites"]
            assert sites == sorted({d, *(h for h in pos[:3] if h != sink)})
            exact = []
            for i, cut in enumerate(case["cuts"]):
                assert LAB["flight"](cut["prefix"], q, chart, sink)[0] == path[:i]
                assert all(
                    (cut["prefix"].get(h, "") + cut["books"]["zero"].get(h, ""))
                    == prior["words"].get(h, "")
                    for h in set(cut["books"]["zero"]) | {str(h) for h in sites}
                )
                ds = table(cut, sites, chart, sink, dose)
                gram_check(ds, sites)
                exact.append(ds)
            assert len(exact) == min(3, len(pos)) and all(t == exact[0] for t in exact)
            ds = exact[0]
            sq = tuple(ds[d, h] for h in pos[:3] if h != sink)
            projections = ()
            sign = bound = None
            timed = q in pos[1:]
            if len(sq) == 3 and pos[1] != d:
                a, b, c = pos[:3]
                projections = tuple(sq[1] + ds[b, h] - ds[d, h] for h in (a, c))
                if all(v > 0 for v in projections) or all(v < 0 for v in projections):
                    sign = 1 if projections[0] > 0 else -1
                    if timed:
                        bound = sum(
                            sqrt(float(abs(v))) for v in projections
                        ) ** 2 / sqrt(float(sq[1]))
            answer[key, q] = (sq, projections, sign, bound, timed)
            print(
                level,
                dose,
                key,
                q,
                "r",
                [round(sqrt(float(v)), 5) for v in sq],
                "inward sign",
                sign,
                "min |a|",
                round(bound, 5) if bound is not None else None,
            )
            if "radar" in case:
                cleared, armed = case["radar"]
                assert cleared["stamp"] == armed["stamp"] and (d in pos[1:]) == (
                    armed["stamp"] is not None
                )
                masks = bytes([b & ~8 for b in range(256)])
                for book in (cleared, armed):
                    words = book["pages"]
                    assert LAB["flight"](words, q, chart, sink)[0] == path
                    assert words.keys() == prior["words"].keys()
                    assert all(
                        bytes.fromhex(p).translate(masks)
                        == bytes.fromhex(prior["words"][h]).translate(masks)
                        for h, p in words.items()
                    )
                assert all(
                    not (b & 8)
                    for p in cleared["pages"].values()
                    for b in bytes.fromhex(p)
                )
                tags = [
                    b // 8 & 1
                    for b in bytes.fromhex(armed["pages"][label])
                    if b % 8 >= 3
                ]
                where = pos.index(d) if d in pos else len(pos)
                assert tags == [
                    int(i > where) for i, v in enumerate(pos) if i > 0 and v == q
                ]
                assert any(tags) == (key == "268/3")
                if any(tags):
                    assert (prior["startCredit"], tags.index(1) + 1) == (
                        (1783, 4) if q == 440 else (2050, 6)
                    )
                    print(
                        "source echo",
                        level,
                        key,
                        q,
                        prior["startCredit"],
                        prior["startCredit"] + tags.index(1) + 1,
                    )

    def step(key, q):
        radii = answer[key, q][0]
        return radii[1] - radii[0]

    if level == 1:
        assert step("66/1", 51) > 0 > step("primed", 51)
    else:
        assert step("268/0", 440) > 0 > step("268/0", 258)
        for formation in ("26/1", "268/1"):
            assert step(formation, 440) < 0 < step(formation, 258)
        assert answer["26/1", 78][3] > 2.27
    return answer


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (1, 2):
        for dose in (48, 96):
            analyse(level, dose)
