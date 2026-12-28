"""Verify the two return curves on 47's dated books and trace every admitted unit."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from apparatus import ARMS, CALLER, HALF, HELD, HOLD, OPEN, dose, key, settings  # noqa: E402

sys.path.insert(0, str(HERE.parents[1]))
from read_beams import AMP, CUT, after_source, book, incidence, load  # noqa: E402


def curve(rates):
    r, half, full = (rates[g] for g in (HOLD, HALF, OPEN))
    d = (full - 2 * half + r) / (full - half)
    k = (full - r) * (1 - d)
    assert k > 0 and 0 <= d < 1
    return r, k, d


def measure(state, source, raw, n, a, left, right, check_turns):
    words = book(raw)
    records, _, _, sent, got, _, _ = incidence(state, words)
    assert sent.keys() == got.keys()
    fractions = {26: a, 30: a, 13: left, 51: right}
    # 47 alone can count its two return lanes, including absence.
    local = [r for r in records if r[0] == CALLER]
    denominators = [
        sum(r[3] == state[CALLER]["near"].index(near) for r in local)
        for near, _ in ARMS
    ]
    assert denominators == [n, n]
    returns = [
        sum(r[3] == 3 + state[CALLER]["priority"].index(near) for r in local)
        for near, _ in ARMS
    ]
    rates = [Q(h, n) for h in returns]
    counted = Counter()
    distal_echoes = [0, 0]
    used = set()
    examples = []
    local_patterns = []
    for side, (near, far) in enumerate(ARMS):
        starts = sorted(
            t for t, i in got.items() if t[0] == CALLER and records[i][0] == near
        )
        local_patterns.append([])
        for shot, first in enumerate(starts, 1):
            t = first
            visited = []
            while True:
                h, at, stamp, is_credit, _, _ = records[got[t]]
                assert is_credit >= 3 and t not in used
                used.add(t)
                visited.append(h)
                if h not in fractions:
                    break
                assert h in (near, far)
                count = stamp - source[h]["credit"]
                f = fractions[h]
                if (
                    count * f.numerator // f.denominator
                    == (count - 1) * f.numerator // f.denominator
                ):
                    break
                next_index = got[t] + 1
                successor = records[next_index]
                assert successor[0] == h and successor[1] == at + 1 and successor[3] < 3
                t = successor[4]
                assert sent[t] == next_index
            if h == CALLER:
                counted[near] += 1
                if far in visited:
                    distal_echoes[side] += 1
                if not any(w["arm"] == near for w in examples):
                    examples.append(
                        dict(
                            arm=near,
                            shot=shot,
                            stops=visited,
                            issued=records[sent[first]][:3],
                            ticket=first,
                            returned=records[got[t]][:3],
                            returnTicket=t,
                        )
                    )
                local_patterns[-1].append(shot)
    assert used == {
        t
        for t in sent
        if t[0] in fractions or (t[0] == CALLER and records[got[t]][0] in fractions)
    }
    assert returns == [counted[h] for h, _ in ARMS]
    balanced = True
    for h, f in fractions.items():
        row = words.get(h, b"")
        by_port = [sum((byte & 7) == d for byte in row) for d in range(3)]
        earned = sum((byte & 7) >= 3 for byte in row)
        balanced &= len(set(by_port)) == 1 and sum(by_port) == f * earned
    if check_turns:
        assert balanced and distal_echoes == [0, 0]
    return rates, examples, balanced, local_patterns, distal_echoes


def source_prefix(seed):
    archive = load(
        CUT / "nested_sources/books-202-1501.json.gz"
        if seed == 1501
        else AMP / "parity_report/recovery/held/books.json.gz"
    )
    return archive["modes"]["location"]["runs"], {
        int(h): v for h, v in archive["sites"].items()
    }


def verify():
    books = load(HERE / "books.json.gz")
    assert set(books) == {f"{s}/{m}" for s in (1501, 1502) for m in range(16)}
    table = {}
    examples = {}
    source_margins = {}
    warm_balanced = 0
    echo_histograms = {}
    phase_groups = {}
    side_dates = {}
    partition = {}
    phases = {s: set() for s in (1501, 1502)}
    for seed in phases:
        prefix, sites = source_prefix(seed)
        count_mass = Counter()
        mechanical = {}
        phase_groups[str(seed)] = {}
        for m in range(16):
            source = after_source(sites, book(prefix[str(m)]["words"]))
            active = {CALLER, *(h for arm in ARMS for h in arm)}
            homes = active | set().union(*(source[h]["near"] for h in active))
            signature = tuple(
                (
                    source[h]["hand"],
                    source[h]["credit"],
                    source[h]["debit"],
                    *source[h]["sent"],
                )
                for h in sorted(homes)
            )
            mechanical.setdefault(signature, []).append(m)
            bits = [source[h]["debit"] - source[h]["credit"] - 3 for h in (0, 2, 4, 6)]
            assert (
                all(bit in (0, 1) for bit in bits)
                and sum(bits) % 2 == m.bit_count() % 2
            )
            count_mass[sum(bits[:2]), sum(bits[2:])] += Q(2 + (-1) ** sum(bits), 32)
            row = books[f"{seed}/{m}"]
            assert set(row) == {key(*s) for s in settings()}
            responses = {}
            for a, left, right in settings():
                setting = key(a, left, right)
                n = dose(a, left, right)
                warm, survey = row[setting]
                _, _, balanced, _, _ = measure(
                    source, source, warm, n, a, left, right, False
                )
                warm_balanced += balanced
                state = after_source(source, book(warm))
                rates, witness, _, patterns, echoes = measure(
                    state, source, survey, n, a, left, right, True
                )
                responses[a, left, right] = rates
                label = f"{seed}/{setting}"
                hist = echo_histograms.setdefault(label, Counter())
                hist[str(echoes)] += 1
                for rate, far in zip(rates, (left, right), strict=True):
                    assert rate == 3 * a / (9 - a * far)
                data = dict(
                    inwardPerArm=n,
                    leftReturns=int(n * rates[0]),
                    rightReturns=int(n * rates[1]),
                )
                assert table.setdefault(setting, data) == data
                if a == OPEN and left == right == HELD:
                    phases[seed].add(tuple(tuple(x) for x in patterns))
                    classes = phase_groups[str(seed)]
                    classes.setdefault(str(patterns), []).append(m)
                    if m in (0, 4):
                        side_dates[f"{seed}/{m}"] = witness
                    if m == 0:
                        examples[str(seed)] = witness
            for a in (OPEN, HALF):
                for side in (0, 1):
                    r, k, d = curve(
                        {g: responses[a, g, g][side] for g in (HOLD, HALF, OPEN)}
                    )
                    assert (r, k, d) == (a / 3, a * a / 27, a / 9)
                    assert (
                        r + k * HELD / (1 - d * HELD) == responses[a, HELD, HELD][side]
                    )
                    assert (
                        responses[a, OPEN, HOLD][side]
                        == responses[a, (OPEN, HOLD)[side], (OPEN, HOLD)[side]][side]
                    )
                    assert (
                        responses[a, HOLD, OPEN][side]
                        == responses[a, (HOLD, OPEN)[side], (HOLD, OPEN)[side]][side]
                    )
        partition[str(seed)] = sorted(mechanical.values())
        assert all(
            sum((-1) ** m.bit_count() for m in members) == 0
            for members in mechanical.values()
        )
        source_margins[str(seed)] = [
            [str(count_mass[x, y]) for y in range(3)] for x in range(3)
        ]
    return dict(
        openings=[1501, 1502],
        futureCounterClasses=partition,
        orderedReturns=phase_groups,
        heldTicketSamples=side_dates,
        actualDistalRoundTrips=echo_histograms,
        preparations=32,
        windows=2 * len(books) * len(table),
        completedWarmUps=warm_balanced,
        pairedSettings=table,
        sourceAtHalf=source_margins,
        examples=examples,
        distinctHeldShotPatterns={str(s): len(values) for s, values in phases.items()},
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    readings = json.dumps(verify(), indent=2, sort_keys=True) + "\n"
    target = HERE / "readings.json"
    if args.record:
        target.write_text(readings)
    assert target.read_text() == readings
    print("Two measured load curves, held exposures and every dated ticket verified.")
