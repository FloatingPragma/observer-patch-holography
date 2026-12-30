"""Predict independent free flights from pre-release journals and compare the work ruler."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RULER = run_path(str(HERE.parents[2] / "read.py"))
R = run_path(str(HERE.parents[5] / "read.py"))
load = RULER["load"]


def forecast(chart, sink, doors, h):
    # All working homes have one resident after clearance, so one fresh
    # grant travels alone until collected. Each signed issue rotates one door.
    ready = doors.copy()
    path = []
    while h != sink:
        port = ready[h]
        v = chart[h][0][port]
        path.append((h, port, v))
        ready[h] = (port + 1) % 3
        h = v
    return path


def sign(a):
    return (a > 0) - (a < 0)


def run():
    book = load(HERE / "books.json.gz")
    source = load(HERE.parents[5] / "late.json.gz")["2"]
    chart = {int(h): row for h, row in source["chart"].items()}
    d, sink = source["target"], source["sink"]
    original = R["survey"](source["survey"][0], chart, sink)
    common, end = R["flight"](source["formation"], 268, chart, sink)
    active, end2 = R["flight"](source["probes"]["268"][0], 268, chart, sink)
    assert len(common) == 860 and active[:860] == common and end == d and end2 == sink
    tail, stop = R["flight"](book["delayed"], d, chart, sink)
    assert active[860:] == tail and len(tail) == 11 and stop == sink
    assert all(
        source["formation"].get(str(h), "") + book["delayed"].get(str(h), "")
        == source["probes"]["268"][0].get(str(h), "")
        for h in chart
    )
    sites = sorted({258, 440, *[u for u, _, _ in tail]})
    depth = R["distances"](chart, [d])
    ranged = {}
    for h, _, _ in tail:
        if h != d:
            ranged.setdefault(depth[h], h)
    assert book["ranged"] == sorted(set(ranged.values()) | {258, 440})
    base = Counter(h for h, _, _ in common)
    change = Counter(h for h, _, _ in tail)
    arms = book["cases"]
    assert set(arms) == {"caught", "direct", "delayed"}
    paths = {}
    for key, arm in arms.items():
        # Rebuild stock from the signed transfers and independently compare the
        # bid. Any spare unit after contact would be a second moving body.
        starts = Counter({u: 1 for u in chart})
        if key in ("caught", "delayed"):
            starts[d] -= 1
        if key == "delayed":
            starts[d] += 1  # external continuation granted after interception
        for h, _, v in common + (tail if key != "caught" else []):
            starts[h] -= 1
            starts[v] += 1
        starts[268] += 1
        assert all(starts[h] == 1 for h in chart)
        assert bytes.fromhex(arm["bid"])[0] % 8 < 3
        offsets = base + (change if key != "caught" else Counter())
        incoming = Counter(v for _, _, v in common + (tail if key != "caught" else []))
        ready = {h: (original[h] + offsets[h]) % 3 for h in chart}
        assert sorted(map(int, arm["flights"])) == sites
        for h in sites:
            path, end = R["flight"](arm["flights"][str(h)], h, chart, sink)
            assert end == sink and path == forecast(chart, sink, ready, h)
            paths[key, h] = path
            i = next((i for i, (_, _, v) in enumerate(path, 1) if v == h), None)
            start_debit, start_credit = source["opening"][str(h)]
            assert arm["clocks"][str(h)] == [
                start_debit + offsets[h],
                start_credit + incoming[h],
            ]
            tape = bytes.fromhex(arm["flights"][str(h)][str(h)])
            arrivals = [b for b in tape if b % 8 >= 3]
            assert len(arrivals) == sum(v == h for _, _, v in path)
            if i is not None:
                previous = path[i - 1][0]
                assert chart[h][1][arrivals[0] % 8 - 3] == previous
            else:
                assert not arrivals
            if key == "direct":
                assert (path[0][1] - paths["caught", h][0][1]) % 3 == change[h] % 3
                print(
                    "tracer",
                    h,
                    depth[h],
                    paths["caught", h][0][2],
                    path[0][2],
                    "first return at transfer",
                    i,
                )
    assert arms["delayed"]["flights"] == arms["direct"]["flights"]
    assert arms["delayed"]["clocks"] == arms["direct"]["clocks"]
    assert arms["direct"]["bid"] == arms["delayed"]["bid"]
    for h, first_difference, fork, old_peer, new_peer, old_count, new_count in (
        (258, 4, 281, 286, 258, 1, 4),
        (440, 8, 271, 268, 264, 1, 1),
    ):
        left, right = paths["caught", h], paths["direct", h]
        k = first_difference - 1
        assert left[:k] == right[:k] and left[k][0] == right[k][0] == fork
        assert (left[k][2], right[k][2]) == (old_peer, new_peer)
        assert arms["caught"]["clocks"][str(h)] == arms["direct"]["clocks"][str(h)]
        for arm, n in (("caught", old_count), ("direct", new_count)):
            tape = bytes.fromhex(arms[arm]["flights"][str(h)][str(h)])
            assert sum(w % 8 >= 3 for w in tape) == n
    assert (
        arms["caught"]["flights"]["440"]["440"]
        == arms["direct"]["flights"]["440"]["440"]
    )
    rows = {}
    for key in ("caught", "direct"):
        arm = arms[key]
        for dose in (48, 96):
            ds = RULER["table"](
                {"books": arm["range_books"]}, arm["sites"], chart, sink, dose
            )
            for h in book["ranged"]:
                path = paths[key, h]
                pos = [h] + [v for _, _, v in path[:2] if v != sink]
                RULER["gram_check"](ds, list(dict.fromkeys([d, *pos])))
                sq = tuple(ds[d, z] for z in pos)
                if len(pos) == 3 and pos[1] != d:
                    a, b, c = pos
                    proj = [sq[1] + ds[b, z] - ds[d, z] for z in (a, c)]
                    direction = (
                        sign(proj[0]) if sign(proj[0]) == sign(proj[1]) else "mixed"
                    )
                else:
                    direction = None
                rows[key, dose, h] = (pos, sq, direction)
    # Permit a different stationary radius at every measured site. Each may
    # fill the entire envelope from both preparations and both purchases,
    # independently widened by 0.5% on length. Strict separation below
    # therefore survives common monotone redating and any positive leg times.
    by_site = {}
    for pos, squared, _ in rows.values():
        for h, val in zip(pos, squared, strict=True):
            by_site.setdefault(h, []).append(val)
    band = {
        h: (min(vals) * Fraction(199, 200) ** 2, max(vals) * Fraction(201, 200) ** 2)
        for h, vals in by_site.items()
    }
    for h, expected in ((283, (1, -1)), (286, (-1, 1)), (268, (-1, 1))):
        for k, want in zip(("caught", "direct"), expected, strict=True):
            v = paths[k, h][0][2]
            lo, hi = (h, v) if want == 1 else (v, h)
            assert band[lo][1] < band[hi][0]
    for h in book["ranged"]:
        for dose in (48, 96):
            c = rows["caught", dose, h]
            f = rows["direct", dose, h]
            print(
                "range",
                h,
                "depth",
                depth[h],
                "purchase",
                dose,
                "caught",
                c[0],
                list(map(str, c[1])),
                c[1][1] - c[1][0],
                "accel",
                c[2],
                "direct",
                f[0],
                list(map(str, f[1])),
                f[1][1] - f[1][0],
                "accel",
                f[2],
            )
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
