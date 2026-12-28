"""Read the held prediction solely from the paid comparators, independent of the mounted mode."""

from fractions import Fraction as F
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
REMOTE = HERE.parents[3] / "experiments/particle_identification/photon/resonance"
SECOND = runpy.run_path(str(REMOTE / "second/read.py"))
OLD = SECOND["OLD"]
bit, incoming, load, paired = (OLD[k] for k in ("bit", "incoming", "load", "paired"))
CUTS = {6, 25, 99, 101, 399}
SLOTS = (1, 7, 14)
HELD = "011"


def cutoff(row, roster, threshold):
    return bit(row["power"][str(threshold)], roster)


def calibrated(cases, roster):
    dark = cases["blank/110"]
    bright = cases["blank/101"]
    for key in ("100", "010", "001"):
        assert cutoff(cases[f"blank/{key}"], roster, 99)
        assert not cutoff(cases[f"blank/{key}"], roster, 101)
    assert not cutoff(dark, roster, 6) and cutoff(bright, roster, 399)
    assert not bit(cases["blank/000"]["blankMillionth"], roster)
    # Exact algebra on bounds. If squared lengths are at most a and b,
    # their sum has squared length < cap when cap-a-b > 2 sqrt(ab).
    a = F(6, 100)
    b = 4 * F(101, 100) - F(399, 100)
    cap = F(22, 100)
    assert cap-a-b > 0 and (cap-a-b)**2 > 4*a*b
    # Unknown common blank amplitude <= .001. Measured single vectors include
    # that blank once; their sum differs from the bright-pair response by one blank.
    # sqrt(3.99) > 1.997, so subtracting .001 leaves norm > 1.996.
    assert F(1997, 1000)**2 < F(399, 100)
    residual = 4 * F(101, 100) - F(1996, 1000)**2
    assert residual > 0 and F(1, 4)-a-residual > 0
    assert (F(1, 4)-a-residual)**2 > 4*a*residual


def check():
    bundle = load(HERE / "books.json.gz")
    cases, roster = bundle["cases"], bundle["rosters"]
    predecessor = load(REMOTE / "second/books.json.gz")
    primed = load(REMOTE / "books.json.gz")["cases"]
    earlier = predecessor["cases"]
    old_r = predecessor["rosters"]
    assert all(not cutoff(earlier[k], old_r, 101) for k in ("flight", "6/167/pay", "13/167/pay"))
    assert not cutoff(earlier["6/417/pay"], old_r, 6)
    assert cutoff(earlier["13/417/pay"], old_r, 399)
    sources = ("blank", "flight", "replacement")
    primary = {"000", "100", "010", "001", "110", "101", HELD}
    expected_keys = {f"{source}/{mask}" for source in sources for mask in primary
                     if source == "blank" or mask.startswith("1")}
    assert set(cases) == expected_keys
    dataset = {}
    for key, row in cases.items():
        source, mask = key.split("/")
        assert row["capture"] == primed[f"{source}/0"]["capture"]
        cap = paired(row["capture"], roster)
        assert cap.total() == {"blank": 0, "flight": 16, "replacement": 1}[source]
        active = {n for n, bit in zip(SLOTS, mask) if bit == "1"}
        expected = [417 if n in active else 167 for n in range(1, 15)]
        assert incoming(row["science"], roster, 160) == expected
        assert not incoming(row["science"], roster, 1601)
        assert all(row["science"][u].startswith(tape) for u,tape in row["capture"].items())
        all_tickets = paired(row["science"], roster)
        for payer in expected[int(source != "blank"):]:
            cap.update((payer, v) for v in roster[str(payer)])
        assert cap == all_tickets and all_tickets.total() == {"blank": 42, "flight": 55, "replacement": 40}[source]
        assert SECOND["check_work"](row, 14, roster) == 13
        assert set(map(int, row["power"])) == CUTS
        assert ("blankMillionth" in row) == (mask == "000")
        dataset[key] = {"receiverCredits": len(expected), "driveCredits": [n for n, u in enumerate(expected, 1) if u == 417],
                        "scienceTickets": all_tickets.total(), "workPayouts": 13}
    for key in ("100", "110", "101"):
        control = cases[f"blank/{key}"]
        for source in ("flight", "replacement"):
            equivalent = cases[f"{source}/{key}"]
            assert equivalent["science"]["160"] == control["science"]["160"]
            for field in ("power", "erased25"):
                assert equivalent[field] == control[field]
            assert equivalent["work"]["payout"] == control["work"]["payout"]
            assert equivalent["work"]["refill"] == control["work"]["refill"]
            assert paired(equivalent["work"]["closing"], roster) == paired(control["work"]["closing"], roster)

    # Blind calculation before opening the held power and erased-mode bits.
    calibrated(cases, roster)
    for key, row in cases.items():
        mask = key.split("/")[1]
        passed = [int(t) for t in sorted(CUTS) if cutoff(row, roster, t)]
        dataset[key]["thresholdsExceededHundredths"] = passed
        yes = bit(row["erased25"], roster)
        assert yes == bool(mask.count("1"))
        dataset[key]["erasedExceedsQuarter"] = yes
    held = cases["blank/" + HELD]
    assert cutoff(held, roster, 6) and not cutoff(held, roster, 25)
    assert bit(held["erased25"], roster)
    # (pair - each single + blank) / 2 cancels a common coherent background.
    overlap_low = (F(6, 100) - 2*F(101, 100))/2
    overlap_high = (F(25, 100) - 2*F(99, 100) + F(1, 1000000))/2
    assert (overlap_low, overlap_high) == (F(-49, 50), F(-1729999, 2000000))
    return {"cases": dataset, "archiveReports": len(cases)*6 + 1,
            "overlapStrictBounds": [str(overlap_low), str(overlap_high)],
            "heldWitness": 1601, "targetCredit": 14, "blankExceedsMillionth": False,
            "orderedPayersAtHeldThreshold": incoming(held["power"]["25"], roster, 1601),
            "orderedPayersAfterErasure": incoming(held["erased25"], roster, 1601),
            "commonCreditCalibrations": ["100", "010", "001", "110", "101"]}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    text = json.dumps(check(), indent=2, sort_keys=True) + "\n"
    output = HERE / "readings.json"
    if sys.argv[1:] == ["--record"]:
        output.write_text(text)
    assert output.read_text() == text
    print("13 credit-14 preparations, 79 paid reports. Held pair at most one quarter; erased pair above.")
