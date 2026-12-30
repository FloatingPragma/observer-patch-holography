"""Read separately prepared equal parts and compare two held composite outputs."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "read.py"))
C, W, *_ = READER["PATH"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def main():
    calibration = load(HERE / "books.json.gz")
    portions = load(HERE / "parts.json.gz")
    opening = load(HERE.parent / "books.json.gz")
    plans = run_path(str(HERE / "parts_program.py"))["programs"]()
    assert set(portions) == set(calibration) == {"0", "1"}
    for priority, data in portions.items():
        initial = calibration[priority]
        assert all(data[k] == initial[k] for k in ("neighbours", "priority"))
        doors = {int(k): v for k, v in data["neighbours"].items()}
        slots = {int(k): v for k, v in data["priority"].items()}
        cycle = READER["read_trial"](
            initial["calibration"]["cycle"],
            doors,
            slots,
            (0,) * 144,
            opening[priority]["direct"]["release"],
            False,
        )
        assert len(cycle) == 145 and cycle[-1] == cycle[0] and len(set(cycle)) == 144
        # Recheck composition on every enrolled direction tuple, not only
        # on the comparatively few pooled programs sampled below.
        dial = {state: n for n, state in enumerate(cycle[:-1])}
        for n, state in enumerate(cycle[:-1]):
            for j, step in enumerate(READER["GAIN"]):
                assert dial[READER["next_state"](doors, state, j)] == (n + step) % 144

        assert set(data["cases"]) == {"AA"}
        trials = data["cases"]["AA"]
        assert set(plans) == set(trials)
        finals = {}
        for name, trial in trials.items():
            schedule = tuple(0 if p == "caught" else p for p in plans[name])
            if name == "one-original":
                schedule = (-1,)
            trajectory = READER["read_trial"](
                trial, doors, slots, schedule, opening[priority]["AA"]["release"], True
            )
            assert trajectory[0] == cycle[0]
            finals[name] = dial[trajectory[-1]]
        zero = dial[cycle[0]]
        odd, even, unit = (
            finals[name] for name in ("one-original", "one-middle", "one-second")
        )
        assert (zero, odd, even, unit) == (0, 1, 8, 3)
        for parent in (odd, unit):
            assert not any(2 * k % 144 == parent for k in dial.values())
            # Accounting for two equal daughters leaves an odd residual
            # for either single-payment standard, including after winding.
            assert {(parent - 2 * k) % 2 for k in dial.values()} == {1}
        assert sorted(k for k in dial.values() if 2 * k % 144 == even) == [4, 76]
        for offset in (0, 72):
            a, b = (finals[f"{name}-{offset}"] for name in ("first", "second"))
            assert a == b == 4 + offset
            assert finals[f"pooled-{offset}"] == (a + b) % 144 == even
        choices = {
            (u, d)
            for u in dial.values()
            for d in dial.values()
            if (2 * u + d) % 144 == unit and (u + 2 * d) % 144 == zero
        }
        measured = {(finals[f"u{i}"], finals[f"d{i}"]) for i in range(3)}
        assert choices == measured == {(2, 143), (50, 47), (98, 95)}
        for i in range(3):
            first, second = plans[f"u{i}"], plans[f"d{i}"]
            assert len(first) == len(second) == 7
            assert plans[f"ud{i}"] == first + second
            assert plans[f"uud{i}"] == 2 * first + second
            assert plans[f"udd{i}"] == first + 2 * second
            assert finals[f"uud{i}"] == unit and finals[f"udd{i}"] == zero
            assert finals[f"d{i}"] == (unit - 2 * finals[f"u{i}"]) % 144
            assert finals[f"d{i}"] % 2 == 1
        assert [finals[f"ud{i}"] for i in range(3)] == [1, 97, 49]
        assert {(u - d) % 144 for u, d in measured} == {3}
        assert {(u % unit, d % unit) for u, d in measured} == {(2, 2)}
        for copies in range(144):
            shifts = {copies * 48 * t % 144 for t in range(3)}
            assert len(shifts) == (1 if copies % 3 == 0 else 3)
        # Without pooling the five notebooks, C can tell all three
        # alternative components apart by its last actual payee.
        assert [cycle[finals[f"u{i}"]][0] for i in range(3)] == [33360904, 32674326, W]
        assert [cycle[finals[f"d{i}"]][0] for i in range(3)] == [W, 33360904, 32674326]
    print(
        "No equal sharp pair sums to 1. Both measured equal pairs, 4+4 and 76+76, give 8."
    )
    print("Three equal-priced component pairs give the same two totals, 3 and 0.")
    print(
        "In either component, C's own last payee distinguishes all three assignments."
    )


if __name__ == "__main__":
    assert __debug__
    main()
