"""Recompute the phase-rate decisions from the sealed observer counts."""

import gzip
from itertools import product
import json
from math import atan2, log, pi, sqrt
from pathlib import Path


def clock_interval(book, shots):
    banks = book["ramsey_counts"]
    assert all(sum(counts) == shots for counts in banks)
    x, y = [(a-b)/shots for a, b in banks]
    phase = atan2(y, x)
    half = 4 * (sqrt(log(2 * 65536 / 0.01) / (2*shots)) + 2e-12)
    check = [phase-half, phase+half]
    assert all(abs(a-b) < 1e-12 for a, b in zip(book["phase"], check, strict=True))
    return check


def verify_timing(timing, shots):
    for book in timing:
        p, q = (clock_interval(book[k], shots) for k in ("one", "block"))
        assert p[0] > 0
        duration = [q[0]/p[1], q[1]/p[0]]
        assert all(abs(a-b) < 1e-12 for a, b in zip(book["visits"], duration, strict=True))


def main():
    path = Path(__file__).with_name("records.json.gz")
    data = json.loads(gzip.decompress(path.read_bytes()))
    shots = data["clock_trials"]
    times = data["timing_banks_marked_then_both_clear"]
    for station in times:
        verify_timing(station, shots)
    kept = 0
    for cohort in data["compared"].values():
        certified = 0
        resolved = 0
        for row in cohort["windows_by_address"].values():
            by_station = []
            for book, clocks in zip(row["clocks"], times, strict=True):
                enclosure = []
                for phase, clock in zip(book["phase_banks"], clocks, strict=True):
                    low, high = clock_interval(phase, shots)
                    a, b = clock["visits"]
                    enclosure.append([low/b, high/a] if 0 < low <= high < pi else None)
                by_station.append(enclosure)
                for x, y in zip(enclosure, book["rate_enclosures"], strict=True):
                    if x is None:
                        assert y is None
                    else:
                        assert y is not None
                        assert all(abs(a-b) < 1e-12 for a, b in zip(x,y,strict=True))
            stable = not any(None in band for band in by_station)
            resolved += int(stable)
            tested = []
            if stable:
                for m, a, b in product((1,2), repeat=3):
                    signs = []
                    for x, y, z in by_station:
                        low = a*y[0] + b*z[0] - m*x[1]
                        high = a*y[1] + b*z[1] - m*x[0]
                        signs.append(1 if low > 0 else -1 if high < 0 else 0)
                    if signs[0] == signs[1] != 0:
                        tested.append([-m, a, b])
            assert tested == row["separated"]
            certified += len(tested)
        assert certified == cohort["independently_separated"]
        assert resolved == cohort["three_resolved_clock_spectra"]
        kept += certified

    rephased = data["closest_centre_pair"]["false_timing_resonance"]
    for station in rephased["banks"]:
        verify_timing(station["altered_clear_clocks"], shots)
        assert min(station["separation_in_local_visits"]) > 0

    for arm, panel in data["joined_release"]["arms"].items():
        events = []
        for i, (_, levels, flux, shifts) in enumerate(panel["phase_and_energy_words"], 1):
            marked, = [j for j, v in enumerate(levels) if v >= 3]
            assert flux == int(marked == 2)
            assert shifts == [levels[marked] % 3 - 2, *[v if v < 3 else 0 for v in levels]]
            if marked == 2 and shifts[0] < 0 and all(v > 0 for v in shifts[1:3]):
                events.append(i)
        assert events == [j for j, _ in panel["joined_work_bands"]]
        assert panel["observed_joined"] == [
            sum(bank[j] for j in events) for bank in panel["draws_first_refusal_then_words"]
        ]
        assert all(low > 0 for _, banks in panel["joined_work_bands"] for low, _ in banks)
        assert (arm == "retained") == bool(events)
    print(f"Independently verified {kept} separated clock comparisons and the joined work ledger.")


if __name__ == "__main__":
    main()
