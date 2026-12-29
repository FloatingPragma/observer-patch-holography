"""Reconstruct incoming tickets, calibrate forty affine receiver readings, and score the held banks."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from functools import reduce
import gzip
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
survey = run_path(str(HERE.parent / "read.py"))


def aperture():
    books = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    counts = {}
    for key, sites, cuts, gates, *_ in survey["cases"]():
        if key not in books:
            continue
        row = books[key]
        _, mask, arm = key.split("/")
        region = cuts[8][0]
        for which, blocks in row["calls"].items():
            beam, stop = which.split("/")
            caller = int(beam)
            shutter = None if stop == "open" else int(stop)
            counters = (
                {int(h): v for h, v in row["startCredits"].items()},
                {int(h): v.copy() for h, v in row["startOrdinals"].items()},
                {int(h): v for h, v in row["startVersions"].items()},
            )
            for block, word in enumerate(blocks, 1):
                observed, parked, _ = survey["window"](
                    sites, region, gates, caller, shutter, word, counters
                )
                assert sum(observed) + parked == 48 and parked == (48 if shutter else 0)
                counts[arm, int(mask), caller, block, stop] = observed
    assert len(counts) == 512
    return gates, counts


def independent(equations):
    """Exact row basis, retaining source order and original column order."""
    echelon = {}
    samples = []
    for index, original in enumerate(equations):
        r = list(original)
        for j in sorted(echelon):
            if r[j]:
                pivot = echelon[j]
                r = [pivot[j] * v - r[j] * p for v, p in zip(r, pivot, strict=True)]
                scale = reduce(gcd, r, 0)
                if scale > 1:
                    r = [v // scale for v in r]
        if any(r):
            j = next(i for i, v in enumerate(r) if v)
            echelon[j] = r
            samples.append(index)
    return sorted(echelon), samples


def calibration_design(gates, counts):
    training = sorted(
        k
        for k in counts
        if k[0] == "baseline" and k[2] not in (4, 43) and k[3:] == (1, "open")
    )
    pivots, chosen = independent(counts[k] for k in training)
    assert len(training) == 80 and len(pivots) == len(chosen) == 13
    standards = [g for j, g in enumerate(gates) if j not in pivots]
    return training, [training[i] for i in chosen], standards


def solve(matrix):
    n = len(matrix)
    a = [list(map(F, row)) for row in matrix]
    for i in range(n):
        k = next(k for k in range(i, n) if a[k][i])
        a[k], a[i] = a[i], a[k]
        d = a[i][i]
        a[i] = [x / d for x in a[i]]
        for j in range(n):
            if j != i and a[j][i]:
                z = a[j][i]
                a[j] = [x - z * y for x, y in zip(a[j], a[i], strict=True)]
    return [row[-1] for row in a]


def new_rim():
    data = json.loads(gzip.decompress((HERE / "rim-books.json.gz").read_bytes()))
    original = json.loads(
        gzip.decompress((HERE.parent / "books.json.gz").read_bytes())
    )["1500/0/baseline"]
    _, sites, cuts, gates, *_ = next(
        k for k in survey["cases"]() if k[0] == "1500/0/baseline"
    )
    assert data["sourceCredits"] == original["reportCredits"]
    region = cuts[8][0]
    result = {}
    assert sorted(map(int, data["words"])) == sorted(
        h for h in region if set(sites[h]["near"]) & set(gates)
    )
    for source, blocks in data["words"].items():
        counters = (
            {int(h): v for h, v in original["startCredits"].items()},
            {int(h): v.copy() for h, v in original["startOrdinals"].items()},
            {int(h): v for h, v in original["startVersions"].items()},
        )
        for i, word in enumerate(blocks, 1):
            vec, parked, _ = survey["window"](
                sites, region, gates, int(source), None, word, counters
            )
            assert not parked and sum(vec) == 48
            result[int(source), i] = vec
    return result


def bilateral_standards(gates, targets):
    from collections import deque

    data = json.loads(gzip.decompress((HERE / "standard-books.json.gz").read_bytes()))
    original = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    chosen = None
    for key, sites, cuts, rim, *_ in survey["cases"]():
        if key not in original:
            continue
        _, m, arm = key.split("/")
        assert rim == gates
        row = data[f"{arm}/{m}"]
        assert row["reportCredits"] == original[key]["reportCredits"]
        source = sorted({min(set(sites[g]["near"]) & cuts[8][0]) for g in targets})
        tapes = {int(h): deque(bytes.fromhex(w)) for h, w in row["words"].items()}
        seen = Counter()
        for h in source:
            assert (
                row["sourceOrdinals"][str(h)] == original[key]["startOrdinals"][str(h)]
            )
            slots = []
            for _ in range(3):
                issue = tapes[h].popleft()
                side = issue & 7
                assert 0 <= side < 3
                dest = sites[h]["near"][side]
                entry = tapes[dest].popleft()
                assert (
                    entry & 7 == 3 + sites[dest]["priority"].index(h)
                    and entry >> 3 == issue >> 3
                )
                slots.append(side)
                seen[dest] += 1
            assert sorted(slots) == [0, 1, 2]
        assert not any(tapes.values())
        calibre = [seen[g] for g in targets]
        assert min(calibre) > 0
        for g in targets:
            early, late = (row[k][str(g)] for k in ("early", "late"))
            assert (
                early[0] == late[0] == late[1] == original[key]["startVersions"][str(g)]
            )
            assert (
                early[2] == late[2] == late[3] == original[key]["startCredits"][str(g)]
            )
            assert (
                early[1] - early[0] == early[3] - early[2] == seen[g]
                and early[3] == early[4] == late[4]
            )
        if chosen is None:
            chosen = calibre
        assert chosen == calibre
    return chosen


def mixed_gain(training, rim, dark):
    rows = [[x - z for x, z in zip(v, dark, strict=True)] for v in training + rim]
    piv, selected = independent(rows)
    assert len(piv) == 40
    solution = solve([rows[i] + [48] for i in selected])
    assert all(v > 0 for v in solution)
    return solution, selected


def invariant_distribution(gates, counts):
    source = HERE.parents[1] / "local_preparation/full_stock/local_stress"
    first = json.loads((source / "readings.json").read_text())
    second = json.loads((source / "crossed_source/readings.json").read_text())
    answer = {}
    for arm in ("baseline", "annulus"):
        classes = {}
        for m in range(16):
            reading = tuple(counts[arm, m, 229, 1, "open"])
            classes.setdefault(reading, []).append(m)
        groups = list(classes.values())
        assert groups == [list(range(0, 16, 2)), list(range(1, 16, 2))]
        f = first[arm]["directions"]["compensated"]["weights"]
        f2 = second[arm]["secondProgramme"]["perUnitT"]["originalPlacementCountChanges"]
        robust = json.loads(
            (source / "crossed_source/entropy_bound/readings.json").read_text()
        )["annulus"]["placementCountChanges"]
        assert robust == [2, 2, -2, -4, 2, 2, -1, -1, -8, 0, 8, 2, 0, 0, -1, -1]
        for direction in (
            f,
            f2,
            robust,
            [12 * a + 7 * b for a, b in zip(f, f2, strict=True)],
        ):
            assert [sum(direction[m] for m in group) for group in groups] == [0, 0]
        answer[arm] = [
            {str(h): n for h, n in zip(gates, word, strict=True) if n}
            for word in classes
        ]
    assert answer["baseline"] == answer["annulus"]
    shifts = {}
    for block in (1, 2):
        tv = {}
        for caller in (91, 207, 229, 187, 231, 4, 43):
            mass = Counter()
            for m, change in enumerate(robust):
                mass[tuple(counts["annulus", m, caller, block, "open"])] += change
            tv[str(caller)] = sum(abs(x) for x in mass.values()) // 2
        shifts[str(block)] = tv
    assert [g for g, v in shifts["1"].items() if v == 0] == ["229"] and shifts["2"][
        "229"
    ] == 16
    return dict(
        responseByPlacementParity=answer["baseline"], annularVariationByCaller=shifts
    )


def compare93(gates, counts):
    source = (
        HERE.parents[1] / "local_preparation/full_stock/local_stress/crossed_source"
    )
    bound = json.loads((source / "entropy_bound/readings.json").read_text())["annulus"]
    enrolled = json.loads((source / "readings.json").read_text())["annulus"][
        "donorAdmissions"
    ]
    labels = {
        m: g
        for g in ("twelve", "eleven-other", "thirteen", "eleven-first")
        for m in enrolled[g]
    }
    assert len(labels) == 16
    reference = (0, 2, 6, 8)

    def score(signatures):
        label = {}
        for m in reference:
            label.setdefault(signatures[m], set()).add(labels[m])
        held = [m for m in range(16) if m not in reference]
        correct = [m for m in held if label.get(signatures[m]) == {labels[m]}]
        unresolved = [
            m
            for m in held
            if signatures[m] not in label or len(label[signatures[m]]) != 1
        ]
        classes = {}
        for m, k in enumerate(signatures):
            classes.setdefault(k, []).append(m)
        refines = all(
            len({labels[m] for m in members}) == 1 for members in classes.values()
        )
        return dict(
            classes=list(classes.values()),
            records=[k for k in classes],
            correct=correct,
            unresolved=unresolved,
            refines=refines,
        )

    j = gates.index(93)
    on_copies = score(
        [
            tuple(
                counts["annulus", m, s, b, "open"][j] for s in (4, 43) for b in (1, 2)
            )
            for m in range(16)
        ]
    )
    assert (
        len(on_copies["classes"]) == 4
        and len(on_copies["correct"]) == 12
        and on_copies["refines"]
    )
    native = json.loads(gzip.decompress((HERE / "one-books.json.gz").read_bytes()))
    original = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    by_order = {}
    for key, sites, cuts, rim, *_ in survey["cases"]():
        if key not in original:
            continue
        _, mask, arm = key.split("/")
        m = int(mask)
        assert rim == gates
        for first in (4, 43):
            r = native[f"{arm}/{m}/{first}"]
            old = original[key]
            assert r["reportCredits"] == old["reportCredits"]
            clocks = r["clock93"]
            assert clocks[0] == [old["startVersions"]["93"], old["startCredits"]["93"]]
            counters = (
                {int(h): v for h, v in old["startCredits"].items()},
                {int(h): v.copy() for h, v in old["startOrdinals"].items()},
                {int(h): v for h, v in old["startVersions"].items()},
            )
            out = []
            second = 43 if first == 4 else 4
            for i, caller in enumerate((first, first, second, second)):
                vec, parked, _ = survey["window"](
                    sites, cuts[8][0], gates, caller, None, r["words"][i], counters
                )
                assert not parked and sum(vec) == 48
                assert clocks[i + 1] == [counters[2][93], counters[0][93]]
                assert clocks[i + 1][1] - clocks[i][1] == vec[j]
                if i < 2:
                    assert vec == counts[arm, m, caller, i + 1, "open"]
                out.append(vec[j])
            by_order.setdefault((arm, first), {})[m] = (tuple(out), r["fullBook93"])
    results = {}
    bound_data = run_path(str(source / "entropy_bound/read.py"))
    # Read the gate disposition multiset; combine identical placements when
    # asking what the enrolled post-source bank on each placement reports.
    atoms = bound["elementaryAdmissions"]
    programmes = bound_data["GATES"]
    pre = [programmes[g][0] for _, g in atoms]
    post = [programmes[g][0] + programmes[g][1] for _, g in atoms]
    assert sum(pre) == sum(post) == 1536
    for first in (4, 43):
        records = by_order["annulus", first]
        result = {}
        for col, name in ((0, "fourFrames"), (1, "endingBook")):
            labels93 = [records[m][col] for m in range(16)]
            result[name] = score(labels93)
            classes = {}
            for i, (mask, _) in enumerate(atoms):
                classes.setdefault(labels93[mask], []).append(i)
            measured = bound_data["entropy_product"](classes.values(), pre, post)
            assert measured > 1
            # Scale to [1,2) before taking the bounds on the log. Round the
            # large exact ratio outward so the tail estimate uses small integers.
            power = 0
            while measured >= 2:
                measured /= 2
                power += 1
            precision = 10**12
            lower = F(int(measured * precision), precision)
            upper = lower + F(1, precision)
            log = bound_data["CAPACITY"]["log_enclosure"]
            l2, h2 = log(F(2))
            lo = (power * l2 + (log(lower)[0] if lower > 1 else 0)) / 1536
            hi = (power * h2 + log(upper)[1]) / 1536
            result[name]["changeInNats"] = [
                (10**10 * lo).__floor__() / 10**10,
                (10**10 * hi).__ceil__() / 10**10,
            ]
            if result[name]["refines"]:
                assert lo >= bound["lowerChangeNats"][0]
        assert result["fourFrames"]["classes"] == result["endingBook"]["classes"]
        if first == 4:
            assert result["fourFrames"]["classes"] == on_copies["classes"]
            assert len(result["endingBook"]["correct"]) == 12
        else:
            assert result["endingBook"]["classes"] == [
                [0, 1, 4, 5],
                [2, 3, 6, 7, 10, 11, 14, 15],
                [8, 9, 12, 13],
            ]
        results[str(first)] = result
    return dict(matchedCopies=on_copies, continuing=results)


def run():
    gates, counts = aperture()
    training, _, targets = calibration_design(gates, counts)
    masked = set(training)
    held = sorted(k for k in counts if k[-1] == "open" and k not in masked)
    darks = [v for k, v in counts.items() if k[-1] == "62"]
    assert len(held) == 368 and len(darks) == 64 and all(v == [0] * 40 for v in darks)
    rim = new_rim()
    keys = sorted(rim)
    calibrated = bilateral_standards(gates, targets)
    ranks = {}
    for level, rows in (
        ("originalTraining", [counts[k] for k in training]),
        ("allOriginalOpen", [v for k, v in counts.items() if k[-1] == "open"]),
        ("newRimOnly", [rim[k] for k in keys]),
    ):
        ranks[level] = len(independent(rows)[0])
    swapped = [gates.index(g) for g in (203, 207)]
    illuminated = 0
    for k, v in counts.items():
        a, b = [v[j] for j in swapped]
        assert (a, b) in ((0, 0), (20, 19))
        illuminated += int(a != 0)
    assert illuminated == 64
    results = []
    for gain, zero in (
        ([1] * 40, [0] * 40),
        ([3 + (7 * i) % 17 for i in range(40)], [11 * i - 173 for i in range(40)]),
    ):

        def instrument(row):
            return [g * n + z for g, n, z in zip(gain, row, zero, strict=True)]

        dark = instrument(darks[0])
        # Only fixed total dose and meter displays enter the inverse. Individual
        # native catcher receipts and the independently priced marks are held back.
        inverse, indices = mixed_gain(
            [instrument(counts[k]) for k in training],
            [instrument(rim[k]) for k in keys],
            dark,
        )
        assert inverse == [F(1, g) for g in gain]
        standalone, _ = mixed_gain([], [instrument(rim[k]) for k in keys], dark)
        assert standalone == inverse
        all_open = [v for k, v in counts.items() if k[-1] == "open"]
        assert all(
            sum(
                w * (q - z)
                for w, q, z in zip(standalone, instrument(v), dark, strict=True)
            )
            == 48
            for v in all_open
        )
        for j, g in enumerate(targets):
            i = gates.index(g)
            assert (
                inverse[i] * ((zero[i] + gain[i] * calibrated[j]) - zero[i])
                == calibrated[j]
            )
        drift = 0
        for k in held:
            y = instrument(counts[k])
            recovered = [w * (v - z) for w, v, z in zip(inverse, y, dark, strict=True)]
            assert sum(recovered) == 48 and recovered == counts[k]
            # Leave each catcher blind in turn. Predict its own display in its
            # own units, independently of its held observation on this window.
            for i in range(40):
                others = sum(recovered[:i]) + sum(recovered[i + 1 :])
                assert dark[i] + (48 - others) / inverse[i] == y[i]
            if counts[k][swapped[0]] > 0:
                wrong = y.copy()
                wrong[swapped[0]] += gain[swapped[0]]
                assert (
                    sum(
                        w * (v - z)
                        for w, v, z in zip(inverse, wrong, dark, strict=True)
                    )
                    == 49
                )
                drift += 1
        results.append(
            dict(
                selectedOriginal=sum(i < len(training) for i in indices),
                selectedRim=[
                    keys[i - len(training)] for i in indices if i >= len(training)
                ],
                heldWindows=len(held),
                heldSingleChannelComparisons=40 * len(held),
                oneExtraAt203Detected=drift,
            )
        )
    assert results[0] == results[1]
    first_changed = next(
        (key, (v[swapped[0]], v[swapped[1]]))
        for key, v in sorted(rim.items())
        if v[swapped[0]] * 19 != v[swapped[1]] * 20
    )
    return dict(
        ranks=ranks,
        first229ByPlacementParity=invariant_distribution(gates, counts),
        observer93=compare93(gates, counts),
        heldOldWindowsUsingRimOnly=448,
        gates=gates,
        standards=targets,
        standardPayments=calibrated,
        originalIlluminatedWindows=illuminated,
        firstNew203207Contrast=first_changed,
        rimHomes=len(keys) // 2,
        originalTraining=80,
        originalShutters=64,
        testedReadouts=2,
        gainRecovery=results[0],
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    text = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(text)
    assert path.read_text() == text
    print(
        "The fixed-dose survey recovers the receiver gains and predicts every held single-catcher display."
    )
