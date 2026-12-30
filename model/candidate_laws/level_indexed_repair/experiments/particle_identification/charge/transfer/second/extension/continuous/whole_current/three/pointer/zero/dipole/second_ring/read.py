"""Reconstruct the least-degree separating harmonic moment and inspect freely delivered work."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "program.py"))
meter = run_path(str(HERE.parent / "read.py"))
past = meter["past"]
r = meter["r"]
xy = p["xy"]
chart = p["base"]["chart"]


def responses(old, first, last, mode, weight):
    results = []
    for radius in (4, 5):
        region = set.union(*p["base"]["layers"][: radius + 1])
        boundary = {u: old.get(str(u), "") for u in p["base"]["layers"][radius + 1]}
        f = {u: weight(*v) for u, v in xy.items()}
        results.append(
            meter["meter"](region, f, first, last, boundary, mode == "opposite")[0]
        )
    assert results[0] == results[1]
    return results[0]


def single_route(cut, u, old, mode):
    h = cut[1].copy()
    route = [u]
    while u in cut[0]:
        k = h.get(u, 0)
        h[u] = (k + 1) % 3
        u = chart(u)[k]
        route.append(u)
    assert len(route) - 1 == sum(
        k < 3 for word in old.values() for k in bytes.fromhex(word)
    )
    return route


def main():
    archive = r["load"](HERE / "books.json.gz")
    source = r["load"](HERE.parents[2] / "parts.json.gz")
    assert len(archive) == 4 and source.keys() == archive.keys()
    # Degree two harmonic coordinates (the real and imaginary parts of z^2).
    # With the constant and linear terms these span all harmonic polynomials
    # of degree <=2 in this local plane. Radial second moment agrees by symmetry.
    funcs = [
        lambda x, y: 1,
        lambda x, y: x,
        lambda x, y: y,
        lambda x, y: 2 * x * x + 2 * x * y - y * y,
        lambda x, y: 2 * x * y + y * y,
        p["cubic"],
    ]
    for mode, settings in archive.items():
        start = past["start"](mode, source[mode]["launch"])
        assert set(settings) == {"original", "occupied"}
        for prep, (enrollment, cases) in settings.items():
            missing = p["ring"] if prep == "occupied" else []
            cut, _, _ = past["replay"](
                start,
                {u: 1 for u in missing if u not in start[0]},
                enrollment,
                mode == "opposite",
            )
            before = meter["directions"](cases["blank"][1])
            result = {}
            paths = {}
            assert cases.keys() == p["menus"]().keys()
            for k, f in p["menus"]().items():
                old, survey = cases[k]
                final, _, _ = past["replay"](cut, f, old, mode == "opposite")
                for lane in (0, 1):
                    donors = {u: 1 for u in p["base"]["panel"] if u % 2 == lane}
                    past["replay"](final, donors, survey[lane], mode == "opposite", 2)
                past["replay"](
                    final,
                    dict.fromkeys(p["base"]["panel"], 2),
                    survey[2],
                    mode == "opposite",
                    2,
                )
                after = meter["directions"](survey)
                result[k] = [responses(old, before, after, mode, fn) for fn in funcs]
                assert result[k] == [
                    sum(n * fn(*xy[u]) for u, n in f.items()) for fn in funcs
                ]
                if k.isdecimal():
                    paths[int(k)] = single_route(cut, int(k), old, mode)
            for label, delta in (
                ("original", 324),
                ("translated", 324),
                ("turned", -324),
            ):
                a, b = (result[label + "/" + s] for s in ("positive", "negative"))
                assert a[:-1] == b[:-1] and a[-1] - b[-1] == delta
            assert all(result[str(u)][-1] == 54 for u in p["positive"])
            assert all(result[str(u)][-1] == -54 for u in p["negative"])
            a, b, catch, edge = (
                (32674423, 32674377, 33360993, 33360944)
                if prep == "original"
                else (32674423, 33360911, 33360906, 33360911)
            )
            assert paths[a][-2:] == paths[b][-2:] == [edge, catch]
            assert cases[str(a)][0][str(catch)] == cases[str(b)][0][str(catch)]
            assert len(bytes.fromhex(cases[str(a)][0][str(catch)])) == 1
            if mode == "pulse":
                assert (len(paths[a]) - 1, len(paths[b]) - 1) == (
                    (60, 10) if prep == "original" else (67, 1)
                )
                print(
                    prep,
                    [
                        (
                            label,
                            result[label + "/positive"][-1],
                            result[label + "/negative"][-1],
                        )
                        for label in ("original", "translated", "turned")
                    ],
                    len(paths[a]) - 1,
                    len(paths[b]) - 1,
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
