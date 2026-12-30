"""Acquire or audit the forecast in CLOCK_BRIDGE_PLAN.md using ordinary funded clocks."""

from collections import Counter
from dataclasses import replace
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
AUDIT = run_path(str(HERE / "read.py"))
PANELS = (("near", 0, 2, "native"), ("one", 2, 0, "first"), ("far", 0, 3, "last"))
GEARS = ("direct", "third")
LAUNCHES = (5, 6)
WAITS = (3, 5)
BOOKS = HERE / "clock_bridge.json.gz"


def acquire(level, width):
    import numpy as np

    driver = run_path(str(HERE / "acquire.py"))
    mesh, ids, original = driver["BENCH"]["mount"](level, width)
    raw, choices, _ = AUDIT["reference"](level)
    assert original["sites"] == raw["sites"] and original["initial"] == raw["initial"]
    sites = [ids[u] for u in original["sites"]]
    ring = sites[:6]

    def physical(u):
        assert 0 <= u < mesh.sink
        return int(2 * int(mesh.names[u // 2]) + u % 2) if level == 202 else int(u)

    data = {}
    for mount, a, b, priority in PANELS:
        pair = f"{mount}/{a}/{b}"
        shot, _, _ = choices[pair]
        hands = np.zeros_like(mesh.hand)
        hands[sites[:12]] = original["initial"]
        for previous in original["groups"][f"{mount}/{a}"][:shot]:
            for slot, words in previous.items():
                u = sites[int(slot)]
                paid = sum(w < 3 for w in bytes.fromhex(words))
                hands[u] = (int(hands[u]) + paid) % 3
        occupants = np.zeros_like(mesh.stock)
        occupants[ring] = 1
        for i in AUDIT["MOUNTS"][mount]:
            occupants[sites[6 + i]] = 1
        occupants[ring[b]] = 0
        for gear in GEARS:
            native = driver["mount_meters"](mesh, ring, a, b, divided=(gear == "third"))
            opening, meters = native.with_priorities(mesh, priority, priority)
            stock, hand = occupants.copy(), hands.copy()
            meters.prepare(stock, hand)
            cold = (
                driver["SERVICE"]
                .Settlement(replace(opening, stock=stock, hand=hand))
                .advance()
            )
            assert cold.settled and not len(cold.tape)
            for launch in LAUNCHES:
                for wait in WAITS:
                    run, _ = driver["exposure"](
                        cold, meters, physical, launch, f"w{wait}"
                    )
                    data[f"{pair}/{gear}/{priority}/{launch}/w{wait}"] = run
    return data


def audit(level, held):
    choices, _, enrolled = AUDIT["inspect"](level, f"books{level}.json.gz")
    original = AUDIT["archive"](HERE / f"books{level}.json.gz")
    errors = {"dated": Counter(), "phase-blind": Counter()}
    expected = set()
    for mount, a, b, priority in PANELS:
        pair = f"{mount}/{a}/{b}"
        for gear in GEARS:
            one = enrolled[pair, f"{gear}/{priority}/1/w1"]
            two = enrolled[pair, f"{gear}/{priority}/1/w2"]
            turn1, elapsed1, _ = AUDIT["durations"](one)
            turn2, elapsed2, _ = AUDIT["durations"](two)
            gain = Fraction(elapsed2 - elapsed1, turn2 - turn1)
            for launch in LAUNCHES:
                for wait in WAITS:
                    mode = f"{gear}/{priority}/{launch}/w{wait}"
                    key = f"{pair}/{mode}"
                    expected.add(key)
                    row = AUDIT["dates_at_exposure"](
                        held[key],
                        original["sites"],
                        original["chart"],
                        choices[pair],
                        mode,
                        a,
                        b,
                    )
                    # Forecast uses only the caller issue and first remote receipt of this shot.
                    issue, receipt = row[:2]
                    turn = turn1 + (wait - 1) * (turn2 - turn1)
                    dated_return = one[3] + gain * (receipt + turn - one[2])
                    blind_return = issue + elapsed1 + gain * (turn - turn1)
                    actual = row[3]
                    errors["dated"][gear, actual - dated_return] += 1
                    errors["phase-blind"][gear, actual - blind_return] += 1
    assert set(held) == expected
    return errors


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit(
            "Run with assertions. Use --acquire to regenerate the native books."
        )
    if sys.argv[1:]:
        data = {str(level): acquire(level, 4) for level in (1, 202)}
        assert data["202"] == acquire(202, 6)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        if not BOOKS.exists():
            with BOOKS.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(BOOKS.read_bytes())
    archive = AUDIT["archive"](BOOKS)
    assert set(archive) == {"1", "202"}
    for level in (1, 202):
        errors = audit(level, archive[str(level)])
        print(f"Level {level}. Actual minus forecast in caller ticks:")
        for model, counts in errors.items():
            print(model, sorted(counts.items()))
