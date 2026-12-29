"""Reconstruct paid-work contrasts from the three observers' marked books."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PARTICLES = HERE.parents[2] / "experiments/particle_identification"
READY = PARTICLES / "joint/target_sign/transport/interference/retained/readiness"
prior = runpy.run_path(str(READY / "read.py"))
read_books, meter, energy_sign = (
    prior[k] for k in ("read_books", "meter", "energy_sign")
)
T, A, B, REFERENCE_TERMINAL = (prior[k] for k in ("T", "A", "B", "RECEIVER"))
TERMINALS = (A, B, REFERENCE_TERMINAL)


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def issues(frame, roster, payer):
    local, payments = read_books(frame, roster)
    tape = local.get(payer, [])
    assert all(u == payer and bit == 0 for u, v, bit in payments)
    assert all(kind == "out" and bit == 0 for kind, _, bit in tape)
    assert sum(payments.values()) == len(tape)
    return [v for _, v, _ in tape]


def count_work(record, roster, terminal, pilot, extra):
    sequence = []
    for stage, turns in (
        ("calibration", extra),
        ("opening", 1),
        ("work", None),
        ("closing", 1),
    ):
        frame = record[stage]
        sender = terminal if turns is None else pilot
        payees = issues(frame, roster, sender)
        if turns is not None:
            assert Counter(payees) == Counter({v: turns for v in roster[str(pilot)][0]})
        local, _ = read_books(frame, roster)
        sequence.extend(local.get(terminal, []))
    mark = ("in", pilot, 0)
    assert sequence[: extra + 1] == [mark] * (extra + 1) and sequence[-1] == mark
    between = sequence[extra + 1 : -1]
    assert all(kind == "out" for kind, _, _ in between)
    assert record["status"] == [0] * len(between) + [8]
    return len(between)


def read_panel(filename, doses):
    data = load(HERE / filename)
    original = load(READY / "books.json.gz")
    calibration = load(PARTICLES / "joint/recurring_charge/books.json.gz")
    counts = Counter()
    observed = {}
    assert len(data["priorities"]) == len(original) == 2
    for panel, earlier in zip(data["priorities"], original, strict=True):
        roster = panel["roster"]
        assert roster == earlier["roster"] and roster[str(T)][0] == [
            A,
            REFERENCE_TERMINAL,
            B,
        ]
        full_roster = panel["meterRoster"]
        assert all(full_roster[key] == value for key, value in roster.items())
        q, offsets = meter(roster, calibration["support"], calibration["reporters"])
        assert set(panel["cases"]) == {
            f"{m}/{s}" for m in ("live", "direct") for s in (-1, 0, 1)
        }
        for key, case in panel["cases"].items():
            old = earlier["cases"][key + "/3"]
            holding, hand, sign = energy_sign(old["cuts"][0], roster, q, offsets)
            assert case["spent"] == old["spent"] and holding == 1
            assert sign == int(key.split("/")[1])
            assert set(case["arms"]) == {f"{d}/{n}" for d in (A, B) for n in doses}
            for label, arm in case["arms"].items():
                donor, n = map(int, label.split("/"))
                donated = issues(arm["donation"], roster, donor)
                assert donated.count(T) == n and len(donated) == 3*n
                edges = issues(arm["released"]["issue"], roster, T)
                assert arm["released"]["attempts"] == [0] * n + [8]
                assert arm["shut"]["attempts"] == []
                assert edges == [roster[str(T)][0][(hand + i) % 3] for i in range(n)]
                assert not issues(arm["shut"]["issue"], roster, T)
                gains = []
                for v in TERMINALS:
                    pilot = data["pilots"][str(v)]
                    released = count_work(
                        arm["released"]["meters"][f"{v}/0"], full_roster, v, pilot, 0
                    )
                    blank = [
                        count_work(
                            arm["shut"]["meters"][f"{v}/{k}"], full_roster, v, pilot, k
                        )
                        for k in range(3)
                    ]
                    assert blank == [blank[0] + k for k in range(3)]
                    gains.append(released - blank[0])
                    counts["marked windows"] += 4
                assert gains == [edges.count(v) for v in TERMINALS]
                p, z = gains[0] - gains[2], gains[1] - gains[2]
                assert sum(gains) == n
                assert observed.setdefault((sign, n), (p, z)) == (p, z)
                counts["matched releases"] += 1
    return counts, observed


def read():
    counts, observed = read_panel("books.json.gz", range(4))
    held_counts, held = read_panel("held-books.json.gz", (4, 5, 6))
    assert counts == {"marked windows": 1152, "matched releases": 96}
    assert held_counts == {"marked windows": 864, "matched releases": 72}
    for (sign, n), contrasts in held.items():
        assert contrasts == observed[sign, n - 3]
    matrix = [observed[s, 1] for s in (-1, 0, 1)]
    assert matrix == [(-1, -1), (0, 1), (1, 0)]
    for s in (-1, 0, 1):
        p, z = observed[s, 1]
        assert observed[s, 2] == (z, z - p)
        assert observed[s, 3] == observed[s, 0] == (0, 0)
    centered = [[x - y for x, y in zip(v, matrix[1])] for v in (matrix[0], matrix[2])]
    (x, u), (y, v) = centered
    minor = x * v - y * u
    assert minor == 3
    # A three-component enrollment is specified independently of readout.
    weights = (2, 3, 5)
    means = [
        Fraction(sum(w * v[j] for w, v in zip(weights, matrix)), sum(weights))
        for j in range(2)
    ]
    p, z = means
    recovered = [(1 - p - z) / 3, (1 + 2 * z - p) / 3, (1 + 2 * p - z) / 3]
    assert recovered == [Fraction(w, sum(weights)) for w in weights]
    return dict(
        counts=counts,
        held=held_counts,
        minor=minor,
        singles=matrix,
        mixture=list(map(str, recovered)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(json.dumps(read(), indent=2))
