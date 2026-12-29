"""Verify matched issue/receipt pairs, rank work lengths against actual return dates."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
WORK = run_path(str(HERE.parent / "read.py"))
load, trace = WORK["load"], WORK["TRACE"]
N = 24


def check_ray(h, prior, stage, landmarks, roster):
    ray = trace(h, stage["words"], roster)
    assert stage["clocks"] == [
        a + ray[1:].count(v) for a, v in zip(prior, landmarks, strict=True)
    ]
    return ray


def take(row, landmarks, roster):
    records = defaultdict(list)
    assert len(landmarks) == len(row["drivers"]) == 5
    for i, (anchor, driver) in enumerate(zip(landmarks, row["drivers"], strict=True)):
        prior = row["start"]
        assert len(driver) == N
        for shot, stage in enumerate(driver, 1):
            inquiry = stage["query"]
            path = check_ray(anchor, prior, inquiry, landmarks, roster)
            contacts = {
                str(j)
                for j, target in enumerate(landmarks)
                if i != j and target in path[1:]
            }
            assert set(stage["replies"]) == contacts
            for j, target in enumerate(landmarks):
                if i == j or str(j) not in contacts:
                    continue
                hit = path.index(target, 1)
                home = [idx for idx in range(hit + 1, len(path)) if path[idx] == anchor]
                elapsed = timing = None
                if home:
                    ret = home[0]
                    elapsed = path[1 : ret + 1].count(anchor)
                    depart = max(idx for idx in range(hit) if path[idx] == anchor)
                    assert (
                        path[depart + 1 : ret + 1].count(anchor) == 1
                        and path[hit + 1 : ret + 1].count(anchor) == 1
                    )
                    timing = (
                        prior[i],
                        prior[j] + 1,
                        prior[i] + elapsed,
                        ret,
                        hit,
                        depart,
                    )
                follow = stage["replies"][str(j)]
                answer = check_ray(
                    target, inquiry["clocks"], follow["answer"], landmarks, roster
                )
                control = check_ray(
                    target, prior, follow["no_query"], landmarks, roster
                )
                paid = (
                    (1 + inquiry["clocks"][i] - prior[i])
                    if anchor in answer[1:]
                    else None
                )
                wait = inquiry["clocks"][j] - prior[j] - 1
                assert wait >= 0
                records[i, j].append(
                    dict(
                        shot=shot,
                        elapsed=elapsed,
                        paid=paid,
                        control=anchor in control[1:],
                        same=answer == control,
                        wait=wait,
                        timing=timing,
                    )
                )
            prior = inquiry["clocks"]
    return records


def compare(rows, lengths, width, code):
    def spectra(pair, name):
        return [t[name] for t in rows[pair] if t[name] is not None]

    print(f"Collar {width}, date 1{code}")
    minima = {}
    for i in range(5):
        for j in range(5):
            if i == j:
                continue
            pair = i, j
            group = rows[pair]
            natural = spectra(pair, "elapsed")
            paid = spectra(pair, "paid")
            minima[pair] = min(natural, default=None)
            print(
                f" {i}>{j}: {len(group):2}/24 arrive; {len(natural):2} echo {dict(sorted(Counter(natural).items()))}; "
                f"{len(paid):2} paid {dict(sorted(Counter(paid).items()))}; "
                f"{sum(t['control'] for t in group):2} no-query"
            )
    groups = [rows[i, j] for i in range(4) for j in range(4) if i != j]
    print(
        "tetra counts",
        len(groups) * N,
        sum(map(len, groups)),
        sum(t["elapsed"] is not None for g in groups for t in g),
        sum(t["paid"] is not None for g in groups for t in g),
        sum(t["control"] for g in groups for t in g),
    )
    print(
        "minimum four-direction results",
        [[minima[i, j] for j in range(4) if j != i] for i in range(4)],
    )
    shared = []
    for i in range(4):
        dates = {
            j: {t["shot"]: t for t in rows[i, j] if t["elapsed"] is not None}
            for j in range(4)
            if j != i
        }
        for j, k in combinations(dates, 2):
            distance = lengths[tuple(sorted((i, j)))] - lengths[tuple(sorted((i, k)))]
            for s in sorted(dates[j].keys() & dates[k].keys()):
                a, b = dates[j][s], dates[k][s]
                if (a["elapsed"] - b["elapsed"]) * distance < 0:
                    shared.append((i, j, k, s, a["timing"], b["timing"], distance))
    shots = [t for group in groups for t in group]
    # The first pulse launched from the original post-report cut is distinguished
    # from all the later launches that include earlier pulses in their history.
    initial = [t for t in shots if t["shot"] == 1]
    tally = (
        len(initial),
        sum(t["elapsed"] is not None for t in initial),
        len(shots),
        sum(t["elapsed"] is not None for t in shots),
        sum(t["paid"] is not None for t in shots),
        sum(t["control"] for t in shots),
        sum((t["paid"] is not None) != t["control"] for t in shots),
        len(shared),
    )
    expected = {
        ("3", 1): (7, 2, 154, 79, 84, 83, 103, 4),
        ("3", 2): (3, 0, 158, 80, 82, 86, 98, 13),
        ("5", 1): (5, 0, 154, 81, 93, 87, 92, 5),
        ("5", 2): (3, 0, 165, 88, 92, 91, 93, 10),
    }
    assert tally == expected[width, code] and all(minima[p] for p in minima)
    # If individual sender units symmetrize all raw minima, the product around
    # each triangle must equal the opposite product. Use integer arithmetic.
    ratios = []
    for i, j, k in combinations(range(4), 3):
        a = minima[i, j] * minima[j, k] * minima[k, i]
        b = minima[i, k] * minima[k, j] * minima[j, i]
        ratios.append(Fraction(a, b))
    assert all(v == 1 for v in ratios) == ((width, code) == ("5", 2))
    fits = []
    for i in range(4):
        factors = {
            Fraction(minima[i, j] ** 2, 1) / lengths[tuple(sorted((i, j)))]
            for j in range(4)
            if j != i
        }
        fits.append(len(factors) == 1)
    assert not all(fits)
    if (width, code) == ("5", 1):
        assert (minima[1, 0], minima[1, 2]) == (1, 4)
        assert lengths[1, 2] / lengths[0, 1] == Fraction(281, 190) < 9
    if (width, code) == ("3", 2):
        a = next(t for t in rows[0, 1] if t["shot"] == 14)
        b = next(t for t in rows[0, 2] if t["shot"] == 14)
        assert (a["timing"][:3], b["timing"][:3]) == ((22, 30, 25), (22, 23, 23))
        assert (lengths[0, 1] * 288, lengths[0, 2] * 288) == (187, 190)
    print(
        "first-cut contacts/returns",
        tally[:2],
        "query-off changes",
        tally[-2],
        "cyclic ratios",
        ratios,
        "sender fits",
        fits,
    )
    print("opposing shared-launch rankings", len(shared), shared[:1])


def main():
    archive = load(HERE / "books.json.gz")
    work = load(HERE.parent / "books.json.gz")
    standa = load(HERE.parents[3] / "dates.json.gz")
    for width, r in archive.items():
        land, roster = r["landmarks"], r["roster"]
        assert land == work[width]["landmarks"]
        sector = WORK["SIX"]["SECTOR"]
        ch = WORK["CHANNEL"]
        decoder = ch["date_decoder"](standa[width]["tests"]["00/00"], land[-1])
        assert set(r["settings"]) == {"/".join(h) for h in sector}
        memo = {}
        index = {}
        for hname, key in r["settings"].items():
            row = r["rows"][key]
            code = WORK["SIX"]["sums"](hname.split("/"))
            old = work[width]["cases"][hname]["ordinary"]
            assert row["start"] == [old["book"]["local"][str(v)][1] for v in land]
            assert ch["decode"](ch["receipts"](row["report"]), decoder) == code
            assert row["report"] == old["to_z"]
            if key not in memo:
                memo[key] = take(row, land, roster)
            if code[1] in index:
                assert index[code[1]] == memo[key]
            else:
                index[code[1]] = memo[key]
        assert set(memo) == set(r["rows"])
        for c, rows in sorted(index.items()):
            old = work[width]["cases"]["00/00"][f"pilot1{c}"]["book"]
            edges = WORK["geometry"](land, roster, old, 96)[0]
            lengths = dict(zip(combinations(range(4), 2), edges, strict=True))
            compare(rows, lengths, width, c)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
