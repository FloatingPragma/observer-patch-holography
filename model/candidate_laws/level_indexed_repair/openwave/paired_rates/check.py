"""Read the archived pilot's inclusive rate contrasts and check two switched-arm controls."""
from fractions import Fraction
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
JOINT = HERE.parents[1] / "experiments/particle_identification/joint"
LATE = JOINT / "weak_weights/late_choice"


def archive(path):
    with gzip.open(path) as stream:
        return json.load(stream)


def inspect_pilot():
    reader = runpy.run_path(str(LATE / "read.py"))
    references = {p["priority"]: p for p in archive(JOINT / "recurring_charge/books.json.gz")["panels"]
                  if not p["gap"]}
    panels = archive(LATE / "books.json.gz")
    gate = reader["W"]
    ports = reader["OUTPUTS"]
    copies = {}
    expected = [(-1, 1, 0), (0, -1, 1), (1, 0, -1)]
    exposures = 0
    for panel in panels:
        ref = references[panel["priority"]]
        reader["check"](panel, ref)
        copies[panel["priority"], panel["marked"], panel["source"]] = panel["crosses"]
        counts = {}
        for arm in panel["crosses"]:
            for setting in arm["settings"]:
                totals = [0, 0, 0]
                for event in setting["issues"]:
                    if event["status"] == 8:
                        assert event["words"] == {}
                        continue
                    local, _ = reader["read_books"](event["words"], ref["roster"])
                    for j, port in enumerate(ports):
                        totals[j] += sum(kind == "in" and src == gate for kind, src, _ in local.get(port, []))
                counts[arm["release"], arm["pilot"], setting["grants"]] = totals
                exposures += 1
        for k in range(3):
            dark, science, pilot, both = (counts[s, p, k] for s, p in ((0, 0), (1, 0), (0, 1), (1, 1)))
            interaction = tuple(b - p - s + d for b, p, s, d in zip(both, pilot, science, dark))
            assert interaction == expected[k]
            assert sum(science) - sum(dark) == sum(both) - sum(pilot) == 1
    for priority, marked in product((0, 1), (False, True)):
        assert copies[priority, marked, reader["PLUS"]] == copies[priority, marked, reader["ZERO"]]
    assert exposures == 96
    print("96 readouts. Mixed source/pilot contrasts on the three outputs:", expected)
    print("All post-flight readout records match for the two source signs in all four panel pairs.")


def switched(rates, intensity, acceptance):
    u, v = rates
    f, g = intensity
    a, b, c, d = acceptance
    return f*a*u, f*b*v, g*c*v, g*d*u


def cross(counts):
    first_a, first_b, second_a, second_b = counts
    return Fraction(first_a * second_b, first_b * second_a)


def check_swaps():
    quarter = Fraction(1, 4)
    stable = (quarter, 2*quarter, 2*quarter, 1)
    assert cross(switched((2, 3), (120, 48), stable)) == Fraction(4, 9)
    # A drift in relative acceptance counterfeits equal rates exactly.
    flat = switched((1, 1), (4, 4), (1, 1, 1, 1))
    biased = switched((1, 4), (4, 4), (1, quarter, quarter, 1))
    assert flat == biased == (4, 4, 4, 4)
    # Equal total flux and stable balanced arms do not fix composition. In the
    # first block (u,v)=(4,1); in the second they are (1,4), then assigned B,A.
    changed_mix = (4, 1, 4, 1)
    assert cross(changed_mix) == 1
    print("The switched ratio recovers 4/9 under factorized gains; two distinct controls give 1.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to check the calibration.")
    inspect_pilot()
    check_swaps()
