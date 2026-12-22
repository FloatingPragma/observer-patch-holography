"""Check the two circular limbs, cubic dark counts and joined work independently."""

from cmath import exp
from hashlib import sha256
from itertools import chain
import json
from math import pi
from pathlib import Path

from ..protected_native_centre.verify import radius, rate_interval, same_law

HERE = Path(__file__).resolve().parent
OMEGA = exp(2j * pi / 3)


def tally_ok(bank, shots, complete=True):
    stopped = bank["commissioning_counts"]
    accepted = bank["accepted"]
    assert sum(stopped) == shots and sum(stopped[5:]) == accepted
    for row in bank["counts"]:
        assert sum(chain.from_iterable(row) if complete else row) == accepted


def overlap(bank, complete=False):
    contrast = []
    for bright, dark in bank["counts"][:2]:
        delta = sum(bright) - sum(dark) if complete else bright - dark
        contrast.append(delta / bank["accepted"])
    return complex(*contrast)


def dark_limits(bank, orientation=1):
    return rate_interval(
        bank["counts"][2 if orientation == 1 else 3][1], bank["accepted"]
    )


def check_number(observed, target, accepted):
    diff = observed - target
    limit = radius(accepted, span=2)
    assert max(abs(diff.real), abs(diff.imag)) <= limit


def verify(data):
    assert (
        data["protocol_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    ready = data["battery_ready"]
    for keyed, place in data["placements"].items():
        for wait, panel in place["holds"].items():
            theta, phi = panel["operators"]
            u, v = exp(1j * theta), exp(1j * phi)
            for m, a, n, b in panel["work_bins"]:
                i, j = m - (ready - a), n - (ready - b)
                assert i in range(3) and j in range(3)
                assert 2 * ready - a - b == m + n - i - j
            lines = []
            for record in panel["stations"]:
                comparison = record["coherent_phase"]
                sharp = record["complete_sharp_work"]
                clocks = record["independent_angle_clocks"]
                mclock, hclock = [clocks[k]["interval"] for k in ("moved", "home")]
                assert mclock[0] <= theta <= mclock[1] and hclock[0] <= phi <= hclock[1]
                for apparatus in comparison.values():
                    for source in apparatus.values():
                        for bank in source.values():
                            tally_ok(bank, data["enrollment_starts"], complete=False)
                for joined in sharp.values():
                    for bank in joined.values():
                        tally_ok(bank, data["enrollment_starts"])
                trials = (
                    ("native", "circle_at_moved", u),
                    ("native", "circle_at_home", v),
                    ("native", "coherent_shared_circle", (u + v) / 2),
                    ("native", "opposite_circle", (u + v).conjugate() / 2),
                    ("copied_moved_angle", "circle_at_moved", u),
                    ("copied_moved_angle", "circle_at_home", u),
                    ("exact_real_cubic", "coherent_shared_circle", OMEGA),
                    ("exact_real_cubic", "opposite_circle", OMEGA.conjugate()),
                )
                for case, code, prediction in trials:
                    arms = comparison[case][code]
                    for path in ("sensing/bypass", "protected/bypass"):
                        summary = arms[path]
                        check_number(overlap(summary), prediction, summary["accepted"])
                    matched = arms["sensing/protected"]
                    check_number(overlap(matched), 1, matched["accepted"])
                    limit = dark_limits(arms["sensing/bypass"])
                    expected_dark = (1 - (OMEGA.conjugate() * prediction).real) / 2
                    assert limit[0] <= expected_dark <= limit[1]
                native = comparison["native"]["coherent_shared_circle"][
                    "sensing/bypass"
                ]
                clear = comparison["clear_same_code"]["coherent_shared_circle"][
                    "sensing/bypass"
                ]
                exact = comparison["exact_real_cubic"]["coherent_shared_circle"][
                    "sensing/bypass"
                ]
                conj = comparison["exact_real_cubic"]["opposite_circle"][
                    "sensing/bypass"
                ]
                assert exact["counts"][2][1] == conj["counts"][3][1] == 0
                low, high = dark_limits(native)
                assert low > dark_limits(exact)[1]
                if wait != "0":
                    assert mclock[1] < hclock[0]
                    for key in ("moved", "home"):
                        x = clocks[key]["interval"]
                        assert x[1] < 2 * pi / 3 or 2 * pi / 3 < x[0]
                for path in sharp["native_sharp"]:
                    reference = sharp["native_sharp"][path]
                    installed = sharp["installed_scalar_after_drive"][path]
                    same_law(reference, sharp["global_routing_phase"][path])
                    same_law(installed, sharp["both_spoiled_references"][path])
                    same_law(reference, installed, collapse_lamp=True)
                same_law(
                    sharp["installed_scalar_after_drive"]["sensing/protected"],
                    sharp["single_spoiled_reference"]["sensing/protected"],
                )
                sharp_installed = sharp["installed_scalar_after_drive"][
                    "sensing/protected"
                ]
                check_number(
                    overlap(sharp_installed, complete=True),
                    OMEGA,
                    sharp_installed["accepted"],
                )
                installed_parked = sharp["installed_scalar_after_drive"][
                    "sensing/bypass"
                ]
                spoof_parked = sharp["single_spoiled_reference"]["sensing/bypass"]
                assert abs(
                    overlap(installed_parked, complete=True)
                    - overlap(spoof_parked, complete=True)
                ) > radius(installed_parked["accepted"], span=2) + radius(
                    spoof_parked["accepted"], span=2
                )
                sharp_exact = sharp["engineered_cubic_sharp"]["sensing/bypass"]
                sharp_native = sharp["native_sharp"]["sensing/bypass"]
                assert abs(overlap(sharp_exact, complete=True) - OMEGA) > 0.1
                lines.append(
                    f"native dark [{low:.6f},{high:.6f}], "
                    f"clear dark {clear['counts'][2][1] / clear['accepted']:.6f}, "
                    f"native sharp {overlap(sharp_native, complete=True):+.6f}, "
                    f"tuned sharp {overlap(sharp_exact, complete=True):+.6f}"
                )
            print(f"{keyed} offers, {wait} sweeps | " + " | ".join(lines))


if __name__ == "__main__":
    verify(json.loads((HERE / "records.json").read_text()))
