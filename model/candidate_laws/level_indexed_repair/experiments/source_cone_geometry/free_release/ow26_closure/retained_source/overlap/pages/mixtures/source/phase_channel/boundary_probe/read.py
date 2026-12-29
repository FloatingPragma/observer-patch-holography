"""Check the date detector, the held path forecasts and the operational counting ceiling."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isclose, log2
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHANNEL = run_path(str(HERE.parent / "read.py"))
TRACE = run_path(str(HERE.parent / "geometry/read.py"))["TRACE"]
load = CHANNEL["load"]


def entropy(counts):
    n = sum(counts.values())
    return -sum(c / n * log2(c / n) for c in counts.values() if c)


def digits(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def check_ceiling(counts, degrees):
    n = sum(counts.values())
    p = {y: Fraction(c, n) for y, c in counts.items()}
    openness = sum(v * log2(degrees[y]) for y, v in p.items())
    gap = sum(v * log2(16 * v / degrees[y]) for y, v in p.items())
    assert isclose(4 - entropy(counts) - openness, gap, abs_tol=1e-12)
    return openness, gap


def survey(width, collar, cohort, prepared, parity, dates, raw_source, panel):
    roster = collar["roster"]
    (z,) = (int(h) for h in roster if h.endswith("364096"))
    w = collar["w"]
    trials = collar["runs"]
    decoders = CHANNEL["date_decoder"](dates["tests"]["00/00"], z)
    pilots = {
        tuple(map(int, k[-2:])): v
        for k, v in trials["00/00"].items()
        if k.startswith("dates/pilot")
    }
    words = tuple(product(range(2), repeat=2))
    degrees = Counter(digits(a, b) for a in words for b in words)
    assert set(pilots) == set(degrees)
    assert all(n == 2 ** y.count(1) for y, n in degrees.items())
    assert check_ceiling(degrees, degrees)[1] == 0

    def readings(run):
        clock = run["start"].copy()
        assert len(run["frames"]) == 16
        hit_w = 0
        for frame in run["frames"]:
            route = TRACE(z, frame, roster)
            hit_w += w in route[1:]
            for i, h in enumerate((w, z)):
                clock[i] += route[1:].count(h)
        assert clock == run["end"]
        arrivals = tuple(CHANNEL["receipts"](f.get(str(w), "")) for f in run["frames"])
        count = Counter(i for row in arrivals for i in row)
        return hit_w, tuple(count[i] for i in range(3))

    meter = {k: readings(v) for k, v in pilots.items()}
    parity_paths = {}
    equal = 0
    for specimen, runs in trials.items():
        s, x = specimen.split("/")
        # Read the two independent signed donor loads before examining either response.
        a = CHANNEL["donor_bits"](raw_source["cases"][s]["pre"], raw_source["hubs"])
        b = CHANNEL["donor_bits"](
            prepared["shots"][specimen]["frames"][0], raw_source["hubs"]
        )
        y = digits(a, b)
        record = dates["tests"][specimen]["ordinary"]
        first = CHANNEL["receipts"](record["words"][str(z)])
        (yy,) = (
            label
            for prefix, label in decoders.items()
            if first[: len(prefix)] == prefix
        )
        assert yy == y
        held = runs["dates/ordinary"]
        assert (
            held["frames"] == pilots[y]["frames"]
            and held["start"] == pilots[y]["start"]
        )
        assert readings(held) == meter[y]
        for mode in ("ordinary", "reversed"):
            sel = tuple(
                v % 2 ^ int(i == 0 and mode == "reversed") for i, v in enumerate(y)
            )
            pr = runs["parity/" + mode]
            readings(pr)
            assert parity_paths.setdefault(sel, pr["frames"]) == pr["frames"]
            assert parity["tests"][specimen][mode]["funded"] == [
                (panel["writers"][i], panel["callers"][i])[v] for i, v in enumerate(sel)
            ]
        equal += held["frames"] == runs["parity/ordinary"]["frames"]
    assert len(parity_paths) == 4
    assert sum(len(runs) for runs in trials.values()) == 57 and equal == 9
    assert meter[0, 0] == meter[0, 1] and degrees[0, 0] != degrees[0, 1]
    indistinguishable = {}
    for code, run in pilots.items():
        local_book = b"".join(bytes.fromhex(f.get(str(w), "")) for f in run["frames"])
        key = run["start"][0], local_book
        indistinguishable.setdefault(key, []).append(code.count(1))
    half_range = max(max(ks) - min(ks) for ks in indistinguishable.values()) / 2
    assert half_range == {"3": 0.5, "5": 1}[width]
    print(
        f"W hits/door counts on date codes 00 and 01: {meter[0, 0]}; reporter swap keeps {equal}/16 whole probe books."
    )

    results = []
    for label, reports in sorted(cohort["outputs"].items()):
        stream = [tuple(n - 1 for _, n in r) for r in reports]
        pairs = list(zip(stream, stream[1:]))
        held_counts = Counter(digits(a, b) for a, b in pairs)
        crossed = Counter(digits(a, b) for a, _ in pairs for _, b in pairs)
        # Cross only the two observed marginals, keeping their multiplicities.
        open_bits, gap = check_ceiling(held_counts, degrees)
        crossed_gap = check_ceiling(crossed, degrees)[1]
        assert any(held_counts[y] == 0 for y in degrees)
        assert set(crossed) == set(degrees)
        assert gap > 0 and crossed_gap < gap
        results.append(gap)
        print(
            f"{label:16} {len(pairs):2d} adjacent pairs, K={open_bits:.6f} bits, gap={gap:.6f}, crossed={crossed_gap:.6f}."
        )
    return results


def main():
    raw_source, _, panels, _ = CHANNEL["SOURCE"]["source_books"]()
    cohort = load(HERE.parents[1] / "books.json.gz")
    prepared, parity, dates = [
        load(HERE.parent / n)
        for n in ("books.json.gz", "reports.json.gz", "dates.json.gz")
    ]
    study = load(HERE / "books.json.gz")
    gaps = []
    for width, col in study.items():
        print("Collar", width)
        gaps.extend(
            survey(
                width,
                col,
                cohort[width],
                prepared[width],
                parity[width],
                dates[width],
                raw_source,
                panels[width],
            )
        )
    assert (
        len(gaps) == 8
        and 0.45014 < min(gaps) < 0.45015
        and 1.00892 < max(gaps) < 1.00893
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
