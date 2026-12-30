"""Read only delivered journals. One local source meter and a later probe."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
M = PARENT["M"]
LAB = M["LAB"]
FLIGHT = run_path(str(HERE.parents[3] / "read.py"))["flight"]
OPS = bytes(i % 8 for i in range(256))
LABELS = ("00", "01", "10", "11")


def sparse_count(words):
    """Minimum number of fixed local entries separating every pair of words."""
    paired = list(combinations(range(4), 2))
    reach = {0: 0}
    # The six pair differences are the finite universe to be covered.
    masks = {
        sum((col[i] != col[j]) << b for b, (i, j) in enumerate(paired))
        for col in set(zip(*words, strict=True))
    }
    for mask in masks:
        for old, length in list(reach.items()):
            both = old | mask
            reach[both] = min(reach.get(both, 7), length + 1)
    return reach.get(63)


def receiver_words(size):
    cuts = {entry["cut"] for entry in size.values()}
    assert len(cuts) == 1
    cut = cuts.pop()
    words = {}
    for label, entry in size.items():
        four = [bytes.fromhex(s).translate(OPS) for s in entry["own"]]
        assert len(four[0] + four[1]) == cut
        words[label] = four[0] + four[1], four[2] + four[3]
    return cut, words


def train(words):
    instrument = []
    for bit in (0, 1):
        # Train each bit using the earliest single signed entry on which it is
        # identifiable for both values of the other bit.
        for i, column in enumerate(zip(*(words[k][bit] for k in LABELS), strict=True)):
            responses = [
                {column[j] for j, k in enumerate(LABELS) if int(k[bit]) == b}
                for b in (0, 1)
            ]
            if len(responses[0]) == len(responses[1]) == 1 and responses[0].isdisjoint(
                responses[1]
            ):
                instrument.append((i, tuple(next(iter(s)) for s in responses)))
                break
        else:
            raise ValueError("No single-entry reader on this training set.")
    return instrument


def decode(instrument, words):
    labels = {}
    for key, pair in words.items():
        bits = []
        for tape, (i, code) in zip(pair, instrument, strict=True):
            op = tape[i]
            bits.append(str(code.index(op)) if op in code else "?")
        labels[key] = "".join(bits)
    return labels


def pooled_sensor(shots):
    """Two independent one-buyer readings for each state of the local instrument."""
    sensor = []
    for stage in ("opening", "pooled"):
        zero, one = [bytes.fromhex(sample).translate(OPS) for sample in shots[stage]]
        i = next(i for i, (u, v) in enumerate(zip(zero, one)) if u != v)
        sensor.append((i, (zero[i], one[i])))
    return sensor


def wait_credits(tape, offset, door):
    assert door >= 3
    stop = tape.index(door, offset)
    return sum(op >= 3 for op in tape[offset : stop + 1])


def compare_intervals(calibrated, shots, measured):
    result = []
    for stage, (time, doorpair) in enumerate(calibrated):
        door = doorpair[0]
        single = shots[("opening", "pooled")[stage]]
        expected = [
            wait_credits(bytes.fromhex(tape).translate(OPS), time, door)
            for tape in single
        ]
        observed = {
            label: wait_credits(words[stage], time, door)
            for label, words in measured.items()
        }
        assert all(observed[k] == expected[int(k[stage])] for k in LABELS)
        assert expected[0] == 1 < expected[1]
        result.append((expected, [observed[k] for k in LABELS]))
    return result


def verify(level, raw, current, calibration):
    row, chart, sites = LAB["panel"](level)
    original = raw["runs"]
    dose, receiver = current["dose"], current["receiver"]
    assert receiver == sites[4]
    counts = Counter()
    ops = {}
    for h in chart:
        four = [
            b"".join(
                bytes.fromhex(page.get(str(h), "")).translate(OPS)
                for page in original[key]["steps"]
            )
            for key in LABELS
        ]
        assert len({len(tape) for tape in four}) == 1
        assert len(set(four)) == 4
        counts[sparse_count(four)] += 1
        ops[h] = four
    assert counts == {2: len(chart)}
    cut, training = receiver_words(current["sizes"][str(dose + 1)])
    sensor = train(training)
    print(
        f"L{level} passive homes {len(chart)}; minimum fixed words {dict(sorted(counts.items()))}"
    )
    print(
        f"  receiver {receiver}, trained at {dose + 1}, pooled cut {cut}, sensors {sensor}"
    )
    for size in (dose, dose + 1, dose + 2):
        cut, data = receiver_words(current["sizes"][str(size)])
        labels = decode(sensor, data)
        if size == dose:
            assert [b"".join(data[key]) for key in LABELS] == ops[receiver]
        print(f"  size {size}: cut {cut}, records decode {[labels[k] for k in LABELS]}")
        calibrated = pooled_sensor(calibration[str(size)])
        stage_labels = decode(calibrated, data)
        print(
            f"    separately calibrated {calibrated}, labels {[stage_labels[k] for k in LABELS]}"
        )
        assert all(stage_labels[k] == k for k in LABELS)
        intervals = compare_intervals(calibrated, calibration[str(size)], data)
        print(f"    local credit intervals (forecast and records) {intervals}")
        (x, first), (y, second) = intervals
        for t in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
            weights = [t / 2 if k[0] == k[1] else (1 - t) / 2 for k in LABELS]
            ex = sum(w * u for u, w in zip(first, weights))
            ey = sum(w * v for v, w in zip(second, weights))
            cov = sum(
                w * (u - ex) * (v - ey) for u, v, w in zip(first, second, weights)
            )
            assert cov == (x[1] - 1) * (y[1] - 1) * (2 * t - 1) / 4
        if size == dose + 1:
            assert all(labels[k] == k for k in LABELS)
    # Equal post-word signed issue/receipt counts fix every site's hand modulo
    # three, net stock and the opening dates of all subsequent local readings.
    for h in chart:
        assert len({tuple(tape.count(i) for i in range(6)) for tape in ops[h]}) == 1
    for h in sites[2:5]:
        variants = [current["probes"][key][str(h)] for key in LABELS]
        assert variants.count(variants[0]) == 4
        hpath, end = FLIGHT(variants[0]["pages"], h, chart, row["sink"])
        primed, end2 = FLIGHT(variants[0]["primed"], h, chart, row["sink"])
        assert end == end2 == row["sink"] and hpath != primed
        print(
            f"  {h}: {len(hpath)} payments, primed {len(primed)}, first exits {hpath[0][1]}, {primed[0][1]}, same path {hpath == primed}"
        )
    # Since the full journal partition is discrete for each home, the union of
    # two such same-trial records has the very same four atoms as either alone.
    for agree in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
        p = [agree / 2 if k[0] == k[1] else (1 - agree) / 2 for k in LABELS]
        for h in sites[2:5]:
            for peer in sites[2:5]:
                assert len(set(zip(ops[h], ops[peer]))) == 4
                conditional = {
                    u: p[i] / sum(w for v, w in zip(ops[h], p) if v == u)
                    for i, u in enumerate(ops[h])
                }
                assert set(conditional.values()) == {1}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    original = LAB["load"](HERE.parent / "books.json.gz")
    new = LAB["load"](HERE / "books.json.gz")
    calib = LAB["load"](HERE / "calibration.json.gz")
    for n in (1, 2):
        verify(n, original[str(n)], new[str(n)], calib[str(n)])
