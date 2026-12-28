"""Recover the two source distributions from dated payments and fixed local kernels."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read_reports import A, B, CUT, after_source, book, incidence, load

TAU = Fraction(1, 2)


def frame(state, raw):
    words = book(raw)
    events, _, _, sent, hit, _, _ = incidence(state, words)
    assert sent.keys() == hit.keys()
    incoming = Counter()
    across = {15: [], 30: []}
    balance = Counter({h: 6 for h in A | B})
    for ticket, i in sent.items():
        h, _, _ = ticket
        v = events[hit[ticket]][0]
        balance[h] -= 1
        balance[v] += 1
        assert events[i][5] == events[hit[ticket]][5]
        incoming[h, v] += 1
        if {h, v} == {15, 30}:
            across[h].append((ticket, events[i][1:3], events[hit[ticket]][1:3]))
    assert sum(balance.values()) == 138 and min(balance.values()) >= 0
    for h in A | B:
        issued = [incoming[h, v] for v in state[h]["near"]]
        assert len(set(issued)) == 1 and issued[0] in (1, 2)
    for h, v in ((15, 30), (30, 15)):
        local_ops = [w & 7 for w in words[h]]
        assert len(across[v]) == local_ops.count(3 + state[h]["priority"].index(v))
        assert len(across[h]) == local_ops.count(state[h]["near"].index(v))
    return (
        after_source(state, words),
        tuple(len(across[h]) - 1 for h in (15, 30)),
        across,
    )


def table(rows, bias):
    result = Counter()
    for x, y, c, sign in rows:
        result[x, y, c] += (1 + bias * sign) / 16
    assert sum(result.values()) == 1
    return result


def transferred_error(target, calibration, direction):
    # Sample a new target on this side using only c. The other side and its
    # joint marginal with c are preserved. No retuning on the target ensemble.
    marginal, reference, counts = Counter(), Counter(), Counter()
    for (x, y, c), p in target.items():
        marginal[(x, y)[1 - direction], c] += p
    for (x, y, c), p in calibration.items():
        reference[(x, y)[direction], c] += p
        counts[c] += p
    regenerated = Counter()
    for (kept, c), p in marginal.items():
        for (other, code), conditional in reference.items():
            if code == c:
                key = (other, kept, c) if direction == 0 else (kept, other, c)
                regenerated[key] += p * conditional / counts[c]
    assert sum(regenerated.values()) == 1
    return (
        sum(abs(target[k] - regenerated[k]) for k in target.keys() | regenerated.keys())
        / 2
    )


def rank(rows):
    matrix = [[Fraction(x) for x in row] for row in rows]
    found = 0
    for j in range(len(matrix[0])):
        pivot = next((i for i in range(found, len(matrix)) if matrix[i][j]), None)
        if pivot is None:
            continue
        matrix[found], matrix[pivot] = matrix[pivot], matrix[found]
        row = matrix[found]
        for i in range(found + 1, len(matrix)):
            scale = matrix[i][j] / row[j]
            matrix[i] = [a - scale * b for a, b in zip(matrix[i], row, strict=True)]
        found += 1
    return found


def rank_certificate(observations, parities):
    # The local records must each determine their own parity for the rectangle
    # argument. This holds for these compact source journals and for the counts.
    for side in (0, 1):
        labels = defaultdict(set)
        for obs, bits in zip(observations, parities, strict=True):
            labels[obs[side]].add(bits[side])
        assert all(len(bits) == 1 for bits in labels.values())
    result = {}
    for u, v in product(range(2), repeat=2):
        pairs = [
            pair for pair, q in zip(observations, parities, strict=True) if q == (u, v)
        ]
        counts = Counter(pairs)
        matrix = [
            [counts[x, y] for y in sorted({b for a, b in pairs})]
            for x in sorted({a for a, b in pairs})
        ]
        assert sum(map(sum, matrix)) == 4
        result[f"{u}{v}"] = dict(weights=matrix, rationalRank=rank(matrix))
    return result


def test_channels(observations, codes, signs):
    result = {}
    for name, registers in codes.items():
        rows = [
            (*obs, c, sign)
            for obs, c, sign in zip(observations, registers, signs, strict=True)
        ]
        minus = table(rows, -TAU)
        plus = table(rows, TAU)
        # Conditional probabilities for each c are ratios of affine forms in t.
        # Agreement at the two references implies constancy throughout the interior.
        result[name] = dict(
            symbols=len(set(registers)),
            forwardAndReverseTV=[
                str(transferred_error(plus, minus, d)) for d in (1, 0)
            ],
            reverseTransferTV=[str(transferred_error(minus, plus, d)) for d in (1, 0)],
        )
    return result


def all_placements(observations, codes):
    """At point preparations a fixed resampling kernel must return a delta law."""
    full = codes["both"]
    by_code = defaultdict(set)
    for pair, symbol in zip(observations, full, strict=True):
        by_code[symbol].add(pair)
    assert all(len(group) == 1 for group in by_code.values())
    count = len(set(observations))
    # Map the two roots' shared four bits to their calibrated joint class.
    # Distinct outputs require disjoint symbol supports even for random encoders.
    labels = {pair: i for i, pair in enumerate(sorted(set(observations)))}
    kept_alphabet = {
        symbol: labels[next(iter(group))] for symbol, group in by_code.items()
    }
    assert len(set(kept_alphabet.values())) == count
    controls = {}
    for mode in ("blank", "only4"):
        first = None
        for i, (x, y) in enumerate(observations):
            for j in range(i + 1, len(observations)):
                other_x, other_y = observations[j]
                if codes[mode][i] == codes[mode][j] and x == other_x and y != other_y:
                    first = [i, j]
                    break
            if first is not None:
                break
        controls[mode] = first
    return dict(
        minimumCommonAlphabet=count,
        measuredClassByMask=[kept_alphabet[c] for c in full],
        sameLeftAndCodeDifferentRight=controls,
    )


def analyze_opening(source, archive, seed):
    states = {int(h): row for h, row in source["sites"].items()}
    counts, journals, parities, signs = [], [], [], []
    codes = defaultdict(list)
    for m in range(16):
        words = book(source["modes"]["location"]["runs"][str(m)]["words"])
        start = after_source(states, words)
        local = {h: start[h]["debit"] - start[h]["credit"] - 3 for h in (0, 2, 4, 6)}
        assert set(local.values()) <= {0, 1}
        x, y = local[4] + local[6], local[0] + local[2]
        counts.append((x, y))
        journals.append(
            tuple(tuple(words.get(h, b"") for h in sorted(r)) for r in (A, B))
        )
        true = (x % 2, y % 2)
        parities.append(true)
        signs.append((-1) ** (x + y))
        for mode, run in archive[f"{seed}/{m}"].items():
            cursor = start
            marks = {h: [] for h in (15, 30)}
            readings = []
            for window in run["frames"]:
                for h in marks:
                    marks[h].append(cursor[h]["credit"] + cursor[h]["debit"])
                cursor, bits, dated = frame(cursor, window)
                readings.append(bits)
            for h in marks:
                marks[h].append(cursor[h]["credit"] + cursor[h]["debit"])
                assert marks[h] == run["marks"][str(h)]
            assert readings[0] == true
            assert readings[1] == (
                local[4] if mode != "blank" else 0,
                local[0] if mode == "both" else 0,
            )
            codes[mode].append(tuple(readings))
            if mode == "blank":
                a, b = readings[0]
                for key, c in (
                    ("empty", 0),
                    ("parityA", a),
                    ("parityB", b),
                    ("jointParity", a ^ b),
                ):
                    codes[key].append(c)
        assert set(archive[f"{seed}/{m}"]) == {"blank", "only4", "both"}
    record = {}
    for name, observations in (("counts", counts), ("compactJournals", journals)):
        bounds = rank_certificate(observations, parities)
        tests = test_channels(observations, codes, signs)
        least = sum(row["rationalRank"] for row in bounds.values())
        candidates = ("blank", "only4", "both")
        exact = [
            c
            for c in candidates
            if tests[c]["forwardAndReverseTV"]
            == tests[c]["reverseTransferTV"]
            == ["0", "0"]
        ]
        assert exact
        winner = min(exact, key=lambda c: tests[c]["symbols"])
        if name == "counts":
            assert (least, tests["jointParity"]["forwardAndReverseTV"]) == (
                4,
                ["1/2", "1/2"],
            )
            assert tests["parityB"]["forwardAndReverseTV"] == ["0", "1/2"]
        record[name] = dict(
            quadrantMatrices=bounds,
            controls=tests,
            arbitraryExposure=all_placements(observations, codes),
        )
        assert record[name]["arbitraryExposure"]["minimumCommonAlphabet"] == (
            9 if name == "counts" else 16
        )
        if tests[winner]["symbols"] == least:
            record[name].update(minimumCommonAlphabet=least, attainingProtocol=winner)
        else:
            record[name].update(
                alphabetLowerBound=least, smallestTestedExact=tests[winner]["symbols"]
            )
    return record


def read():
    archive = load(HERE / "books.json.gz")
    result = {}
    assert len(archive) == 48
    for seed in (1499, 1500, 1501):
        subdir = "nested_sources" if seed == 1501 else ""
        source = load(CUT / subdir / f"books-202-{seed}.json.gz")
        record = analyze_opening(source, archive, seed)
        assert record["compactJournals"]["minimumCommonAlphabet"] == (
            8 if seed == 1501 else 16
        )
        result[str(seed)] = record
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    options = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(read(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "readings.json"
    if options.record:
        dest.write_text(raw)
    assert raw == dest.read_text()
    print(
        "Minimum common alphabets and two-direction transfers verified for all three openings."
    )
