"""Decode the local rail signatures and closed-repeat counts independently."""

from hashlib import sha256
from itertools import chain
import json
from math import inf, log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
THRESHOLD = log(2 * 65536 / 0.01)


def radius(n, span=1):
    return span * sqrt(THRESHOLD / (2 * n)) + 2e-12


def same_law(a, b, collapse_lamp=False):
    n, m = a["accepted"], b["accepted"]
    for row, check in zip(a["counts"], b["counts"], strict=True):
        if collapse_lamp:
            u, v = [map(sum, zip(*line, strict=True)) for line in (row, check)]
        else:
            u, v = [chain.from_iterable(line) for line in (row, check)]
        for x, y in zip(u, v, strict=True):
            assert abs(x / n - y / m) <= radius(n) + radius(m)


def middle_signal(bank, focus):
    return complex(
        *[
            2 * sum(bright[i] - dark[i] for i in focus) / bank["accepted"]
            for bright, dark in bank["counts"]
        ]
    )


def moved_mean_debit(bank, addresses, ready):
    bright, dark = bank["counts"][0]
    return (
        sum(
            (ready - address[1]) * (x + y)
            for address, x, y in zip(addresses, bright, dark, strict=True)
        )
        / bank["accepted"]
    )


def rate_interval(success, n):
    """Invert the two Bernoulli Chernoff tails with the simultaneous budget."""
    observed = success / n

    def divergence(target):
        if target == observed:
            return 0
        if target in (0, 1):
            return inf
        terms = ((observed, target), (1 - observed, 1 - target))
        return sum(a * log(a / b) for a, b in terms if a)

    limits = []
    for outer in (0, 1):
        inner = observed
        for _ in range(55):
            middle = (inner + outer) / 2
            if n * divergence(middle) > THRESHOLD:
                outer = middle
            else:
                inner = middle
        limits.append(outer)
    return limits


def verify(data):
    assert (
        data["protocol_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    ready = data["battery_ready"]
    starts = data["enrollment_starts"]
    for offers, place in data["placements"].items():
        for wait, panel in place["holds"].items():
            focus = []
            for ix, (m, a, n, b) in enumerate(panel["work_bin_addresses"]):
                assert (m - (ready - a), n - (ready - b)) in ((0, 1), (1, 0))
                assert (ready - a) + (ready - b) == m + n - 1
                if (m, a) == (1, ready):
                    focus.append(ix)
            summaries = []
            for station, calibration in zip(
                panel["stations"], data["clocks"], strict=True
            ):
                for mode in station.values():
                    for bench in mode.values():
                        commissioning = bench["commissioning_counts"]
                        n = bench["accepted"]
                        assert (
                            sum(commissioning) == starts and sum(commissioning[5:]) == n
                        )
                        for row in bench["counts"]:
                            assert sum(chain.from_iterable(row)) == n
                nominal = panel["predicted"]["middle_return_real"]
                for name, expected in nominal.items():
                    measured = station[name]["sensing/bypass"]
                    observed = middle_signal(measured, focus)
                    error = radius(measured["accepted"], span=4)
                    assert abs(observed.real - expected) <= error
                    assert abs(observed.imag) <= error
                    phase_calibration = max(
                        map(abs, calibration["third_bypass_phase"]["interval"])
                    )
                    assert abs(observed.imag) + error + phase_calibration < sqrt(3) / 2
                for path in station["marked"]:
                    baseline = station["marked"][path]
                    same_law(baseline, station["shared_route_phase"][path])
                    same_law(
                        baseline, station["installed_plus"][path], collapse_lamp=True
                    )
                    same_law(
                        station["installed_plus"][path],
                        station["both_references_spoof"][path],
                    )
                same_law(
                    station["installed_plus"]["sensing/protected"],
                    station["single_reference_spoof"]["sensing/protected"],
                )
                installed, spoiler = [
                    station[name]["sensing/bypass"]
                    for name in ("installed_plus", "single_reference_spoof")
                ]
                c = middle_signal(station["marked"]["sensing/bypass"], focus)
                target = middle_signal(installed, focus)
                wrong = middle_signal(spoiler, focus)
                error = radius(installed["accepted"], span=4) + radius(
                    spoiler["accepted"], span=4
                )
                assert abs((target - wrong).imag) > error
                assert (
                    abs((target - wrong).imag - sqrt(3) / 2 * c.real) <= error + 0.0042
                )
                repeat = station["marked_threefold"]["sensing/bypass"]
                dark = sum(repeat["counts"][0][1])
                interval = [4 * p for p in rate_interval(dark, repeat["accepted"])]
                assert (
                    interval[0]
                    <= panel["predicted"]["marked_mean_square_threefold_miss"]
                    <= interval[1]
                )
                mark, clear, plate = [
                    station[name]["sensing/protected"]
                    for name in ("marked", "clear", "installed_plus")
                ]
                mark_cost, clear_cost, plate_cost = [
                    moved_mean_debit(bank, panel["work_bin_addresses"], ready)
                    for bank in (mark, clear, plate)
                ]
                if wait != "0":
                    assert abs(mark_cost - clear_cost) > radius(
                        mark["accepted"], span=4
                    ) + radius(clear["accepted"], span=4)
                assert abs(mark_cost - plate_cost) <= radius(
                    mark["accepted"], span=4
                ) + radius(plate["accepted"], span=4)
                summaries.append(
                    f"marked {c.real:+.6f}{c.imag:+.6f}i, installed {target.imag:+.6f}i, "
                    f"single reference {wrong.imag:+.6f}i, cubed miss "
                    f"[{interval[0]:.6f}, {interval[1]:.6f}], "
                    f"moved marked/clear debit {mark_cost:.6f}/{clear_cost:.6f}"
                )
            print(f"{offers} offers, {wait} sweeps | " + " | ".join(summaries))


if __name__ == "__main__":
    verify(json.loads((HERE / "records.json").read_text()))
