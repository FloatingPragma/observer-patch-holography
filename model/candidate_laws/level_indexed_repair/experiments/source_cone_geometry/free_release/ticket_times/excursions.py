"""Find the strongest independently priced path inside one receipt interval."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LABDIR = (
    HERE.parent
    / "ow26_closure/retained_source/overlap/pages/mixtures/source/phase_channel/boundary_probe/six_histories/work_survey/radar"
)
R = run_path(str(LABDIR / "read.py"))
load = R["load"]
WORK = R["WORK"]


def length_bounds(visits, lengths):
    return sum((work * visits[k] for k, work in enumerate(lengths)), Fraction(0))


def signed_excursions(index, start, shots, stations, roster):
    source = stations[index]
    for shot, entry in enumerate(shots, 1):
        path = R["check_ray"](source, start, entry, stations, roster)
        returns = [j for j, node in enumerate(path[1:], 1) if node == source]
        for ordinal, (first, last) in enumerate(pairwise(returns), 1):
            yield shot, first, last, start[index] + ordinal, path[first : last + 1]
        start = entry["clocks"]


def same_observer_maxima():
    # Keep the registered central receiver as the emitter on the wide (1,2) trial.
    # Both archives continue the same driver without restarting its receipt clock.
    key = "01/11"
    old = load(LABDIR / "books.json.gz")["5"]
    held = load(LABDIR / "extension" / "books.json.gz")["5"]
    assert WORK["SIX"]["sums"](key.split("/")) == (1, 2)
    a = old["rows"][old["settings"][key]]
    b = held["rows"][held["settings"][key]]
    stations = old["landmarks"]
    assert str(stations[0]).endswith("364125")
    training = [record["query"] for record in a["drivers"][0]]
    assert (len(training), len(b[0])) == (24, 168)
    shots = training + b[0]
    maxima = [None, None]
    counts = [0, 0]
    for shot, first, last, credit, leg in signed_excursions(
        0, a["start"], shots, stations, held["roster"]
    ):
        assert leg[0] == leg[-1] == stations[0] and stations[0] not in leg[1:-1]
        arm = int(shot > len(training))
        counts[arm] += 1
        if maxima[arm] is None or last - first > maxima[arm][0]:
            maxima[arm] = (last - first, shot, first, last, credit)
    assert counts == [13, 173] and maxima == [
        (44, 20, 10, 54, 36),
        (196, 188, 16, 212, 299),
    ]
    assert all(
        shots[shot - 2]["clocks"][0] + 1 == credit for _, shot, _, _, credit in maxima
    )
    return counts, maxima


def cases():
    old = load(LABDIR / "books.json.gz")
    ext = load(LABDIR / "extension" / "books.json.gz")
    work = load(LABDIR.parent / "books.json.gz")
    for width, r in old.items():
        stations = r["landmarks"]
        roster = ext[width]["roster"]
        for date in (1, 2):
            # Same first ordinary preparation by name as in the native extension.
            h = next(
                k
                for k in sorted(r["settings"])
                if WORK["SIX"]["sums"](k.split("/")) == (1, date)
            )
            a = r["rows"][r["settings"][h]]
            b = ext[width]["rows"][ext[width]["settings"][h]]
            edges = WORK["geometry"](
                stations,
                work[width]["roster"],
                work[width]["cases"][h]["ordinary"]["book"],
                96,
            )[0]
            squares = [edges[i] for i in range(3)]
            enclosures = [WORK["sqrt_enclosure"](q) for q in squares]
            near = {(stations[0], v): i for i, v in enumerate(stations[1:4])}
            near.update({(y, x): v for (x, y), v in list(near.items())})
            best = [None, None]
            profiles = [{}, {}]
            hops = [0, 0]
            for i in range(len(stations)):
                start = a["start"]
                shots = [x["query"] for x in a["drivers"][i]] + b[i]
                for shot, first, last, credit, leg in signed_excursions(
                    i, start, shots, stations, roster
                ):
                    arm = int(shot > 24)
                    hops[arm] = max(hops[arm], last - first)
                    counts = Counter(near[e] for e in pairwise(leg) if e in near)
                    key = tuple(counts[k] for k in range(3))
                    profiles[arm].setdefault(key, (i, shot, first, last, credit))
            for arm, rows in enumerate(profiles):
                lower = [i.lo for i in enclosures]
                upper = [i.hi for i in enclosures]
                key = max(rows, key=lambda k: length_bounds(k, lower))
                assert all(
                    length_bounds(k, upper) < length_bounds(key, lower)
                    for k in rows
                    if k != key
                )
                best[arm] = (
                    key,
                    rows[key],
                    length_bounds(key, lower),
                    length_bounds(key, upper),
                )
            yield width, date, h, stations, hops, best


if __name__ == "__main__":
    counts, maxima = same_observer_maxima()
    for period, count, (n, shot, first, last, credit) in zip(
        ("early", "held"), counts, maxima, strict=True
    ):
        print(
            f"{period}: {count} intervals, W launch {shot}, contacts {first}–{last}, "
            f"W[{credit}] to W[{credit + 1}], longest {n} paid transfers."
        )
    ratio = Fraction(maxima[1][0], maxima[0][0])
    print(
        f"For equal W intervals T, a common minimum transfer duration must be below T/196. "
        f"Its upper bound tightens by {ratio}."
    )
    for width, date, h, _, hops, best in cases():
        print(width, date, h, "maximum number of paid links", hops)
        for counts, (i, shot, first, last, credit), lower, upper in best:
            print(
                "  sender",
                i,
                "launch",
                shot,
                "credit",
                credit,
                "to",
                credit + 1,
                "path",
                first,
                last,
                "edge multiplicities",
                counts,
                "length",
                float((lower + upper) / 2),
            )
