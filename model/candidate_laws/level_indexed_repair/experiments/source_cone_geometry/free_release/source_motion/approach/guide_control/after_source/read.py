"""Check the source clock, paid paths, price controls and transverse motion in the purchased charts."""

from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parents[1] / "read.py"))
RAY, M, work = BASE["RAY"], BASE["M"], BASE["WORK"]
load = M["load"]


def erase_mark(words):
    return {
        h: bytes(v & ~(8 << 3) for v in bytes.fromhex(raw)).hex()
        for h, raw in words.items()
    }


def geometry(s, n, chart):
    c, p, y, f = s["members"]

    def keep(book):
        RAY["certify_column"](book, chart)
        return {j: book.get(j, "") for j in s["local"]}

    survey = {
        "local": s["local"],
        "blank": keep(s["zero"]),
        "columns": {str(n): {j: keep(b) for j, b in s["columns"].items()}},
    }
    ds = RAY["CAL"](survey, s["members"], chart)[n]

    def dot(i, j):
        return (ds[y, i] + ds[y, j] - ds[i, j]) / 2

    def perp(i, j):
        return dot(i, j) - dot(p, i) * dot(p, j) / dot(p, p)

    # Independent source/approach/outgoing spatial tetrahedron and directed component.
    assert perp(c, c) > 0 and perp(c, c) * perp(f, f) - perp(c, f) ** 2 > 0
    assert perp(c, f) > 0
    height2 = perp(c, f) ** 2 / perp(c, c)
    sine2 = perp(c, c) / dot(c, c)
    return ds, height2, sine2


def verify(width, data, paired, archive, n):
    r = data["ring"]
    c = r[0]
    b = archive["sources"][0]
    chart = data["roster"]
    assert [v % 10**6 for v in r] == [
        788037,
        788060,
        788051,
        788054,
        788053,
        788058,
        788063,
        788060,
        788037,
    ]
    assert c == archive["sources"][1]
    summaries = {}
    for mode, t in data["trials"].items():
        setup = t["guide"]
        for job in setup:
            assert job["quiet"] == 0
            site = job["site"]
            for step in job["jobs"]:
                assert M["flight"](site, step["words"], chart) == [site, step["catch"]]
            setup_bid = job["bid"]
            assert setup_bid[:2] == t["ready"][str(site)][:2]
            assert M["flight"](site, setup_bid[2], chart) == [site, setup_bid[1]]
        intended = dict(zip(r[1:-2], r[2:-1], strict=True))
        intended[c] = r[1]
        if mode == "bypass":
            intended[r[1]] = c
        for site, (amount, target, book) in t["ready"].items():
            assert amount == 1 and intended[int(site)] == target
            assert M["flight"](int(site), book, chart) == [int(site), target]
        gross = {}
        common = {}
        for a, row in t["sources"].items():
            occupied = bool(int(a))

            def prices(tape):
                return [
                    M["bid"](where, quote, chart)[0]
                    for where, quote in zip((b, c), tape, strict=True)
                ]

            assert prices(row["before"]) == [2, 2 - occupied]
            for label, ex in row["exposures"].items():
                drive = label != "withheld"
                path = (
                    (r if mode == "ring" else [c, r[1], c])
                    if drive and occupied
                    else [c]
                )
                pulse = ex["source_word"]
                assert M["flight"](c, pulse, chart) == path
                assert ex["return"] == bool(len(path) > 1)
                first, last = ex["source_clock"]
                assert [v - u for u, v in zip(first, last, strict=True)] == [
                    int(ex["return"])
                ] * 2
                if label == "source mark":
                    assert all(
                        v >> 3 & 8 for raw in pulse.values() for v in bytes.fromhex(raw)
                    )
                    other = row["exposures"]["unmarked"]
                    assert erase_mark(pulse) == other["source_word"]
                assert prices(ex["launch_bids"]) == prices(row["before"])
                for h, beam in ex["beams"].items():
                    old = RAY["path"](
                        int(h), archive["trials"]["C3"]["continuation"][h]["cut"], chart
                    )
                    p, y, f = old[-3:]
                    changed = drive and occupied and mode == "ring"
                    z = p if changed else f
                    actual = RAY["path"](int(h), beam["words"], chart)
                    assert actual == old[:-1] + [z] and {str(b), str(c)}.isdisjoint(
                        beam["words"]
                    )
                    price, target, offer = beam["fork_bid"]
                    assert (
                        price == 1
                        and target == z
                        and M["flight"](y, offer, chart) == [y, z]
                    )
                    lo, hi = beam["fork_clock"]
                    assert [j - i for i, j in zip(lo, hi, strict=True)] == [1, 1]
                    assert beam["closing_bids"] == ex["launch_bids"]
                    if label != "source mark":
                        continue
                    assert erase_mark(beam["words"]) == other["beams"][h]["words"]
                    peer = t["sources"]["0"]["exposures"]["source mark"]["beams"][h]
                    assert BASE["endpoint_prefix"](
                        beam["words"], chart, p, y, False
                    ) == BASE["endpoint_prefix"](peer["words"], chart, p, y, False)
                    assert BASE["endpoint_prefix"](
                        beam["words"], chart, y, p, True
                    ) == BASE["endpoint_prefix"](peer["words"], chart, y, p, True)
                    if int(h) == 8:
                        continue
                    s = beam["survey"]
                    both = paired["readings"][f"{mode}/{a}/{h}"]
                    assert (
                        s["members"] == both["members"] == [c, p, y, f]
                        and s["local"] == both["local"]
                    )
                    primary, _, _ = geometry(s, n, chart)
                    ds, h2, sin2 = geometry(both, n, paired["roster"])
                    # Accounting starts immediately before the source drive, after the common guide.
                    prefix = work(pulse) + work(beam["words"])
                    for buyer, book in {
                        "zero": both["zero"],
                        **both["columns"],
                    }.items():
                        total = prefix + work(book)
                        assert total == gross.setdefault((a, buyer), total)
                    for edge, length in ds.items():
                        assert length == common.setdefault(edge, length)
                    if not occupied:
                        summaries[mode, int(h) % 10**6] = (
                            ds[c, p],
                            ds[c, y],
                            ds[c, f],
                            h2,
                            sin2,
                        )
                    for measured in (primary, ds):
                        assert measured[c, p] > measured[c, y]
                        assert (measured[c, f] < measured[c, y]) == (int(h) != 15)
        for (a, buyer), total in gross.items():
            if a == "1":
                compared = gross["0", buyer].copy()
                if mode == "ring" and buyer == "zero":
                    shuttle = r[1]
                    compared[c, chart[str(c)]["doors"].index(shuttle)] += 1
                    compared[shuttle, chart[str(shuttle)]["doors"].index(c)] += 1
                assert total == compared
    short = summaries["ring", 788132]
    long = summaries["ring", 15]
    assert short[1] > long[1]
    # If a genuine radial incremental acceleration is GM/r², its projection
    # onto the measured positive transverse direction is GM*sin(angle)/r².
    ratio = (short[1] / long[1]) * sqrt(long[4] / short[4])
    print(
        width,
        n,
        "ring: squared C ranges (P,Y,F) x",
        3 * n,
        [tuple(int(3 * n * v) for v in arm[:3]) for arm in (short, long)],
        "vacant transverse displacements",
        *(round(sqrt(arm[3]), 8) for arm in (short, long)),
        "positive projected inverse-square ratio long/short",
        f"{ratio:.8f}",
    )
    return summaries


def main():
    old = load(HERE.parents[1] / "books.json.gz")
    for n, filename in ((96, "books"), (192, "held")):
        data = load(HERE / f"{filename}.json.gz")
        charts = load(HERE / f"matched{n}.json.gz")
        for w, box in data.items():
            verify(w, box, charts[w], old[w], n)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
