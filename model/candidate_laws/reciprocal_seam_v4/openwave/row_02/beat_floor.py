"""Two-line frequency floors conditional on the committed-record clock."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import remainder, tau
from pathlib import Path

from . import planck
from ..rest_reference import beat
from ...runner import check


def floor(phases, radius, counts):
    """Line errors relative to one unknown common offset."""
    gap = min(abs(remainder(x - y, tau)) for x, y in combinations(phases, 2))
    low = gap - 2 * radius - 1e-13
    if low <= 0:
        raise ValueError("Unresolved line spacing")
    return dict(
        lines=len(phases),
        counts=counts,
        spacing=gap,
        phase_radius=radius,
        lower_radians=low,
        nominal_lower_eV=planck.ev(low, counts),
    )


def detect(source, target):
    item = next(z for z in source["examples"] if z["footprint"] == 79044327023612)
    assert item["panels"] == ["panel_00", "panel_01"]
    params = source["panels"][item["panels"][0]]
    r = beat.long.history(
        *(params[k] for k in ("charge_A", "write_AH", "birth_first", "gate_reference"))
    )
    check(r[list(beat.long.STOPS)].tolist(), params["stops"])
    signal = 1 + r[::2, 2] - 2 * r[::2, 3]
    mark = 1 + r[::2, 5] - 2 * r[::2, 6]
    readings = []
    for start in beat.STARTS:

        def read(x, w):
            return float(abs(beat.detector(x, w, start)))

        readings.append(
            dict(
                first_sweep=start,
                amplitude=read(signal, target),
                marked=read(mark, target),
                detuned=read(signal, target + 0.02),
            )
        )
    return dict(
        footprint=item["footprint"],
        owners=item["owners"],
        arrival=item["arrival"],
        priority=item["priority"],
        panel=item["panels"][0],
        target=target,
        sweeps=beat.SAMPLES,
        readings=readings,
    )


def read():
    raw = Path(beat.__file__).with_suffix(".json").read_bytes()
    six = json.loads(raw)
    long_raw = (beat.BASE / "long_13952.json").read_bytes()
    src = json.loads(long_raw)
    assert sha256(long_raw).hexdigest() == six["source_sha256"]
    assert src["manifest_sha256"] == six["manifest_sha256"]
    assert sorted(six["panels"]) == sorted(src["panels"]) and len(six["panels"]) == 12
    small = {
        k: floor(r["even_phase"] + r["odd_phase"], 1e-10, 2)
        for k, r in six["panels"].items()
    }

    tomo_raw = Path(__file__).with_name("tomography.json").read_bytes()
    tomo = json.loads(tomo_raw)
    assert tomo["stops"] == [6, 12] and len(tomo["path"]) == 25
    large = {}
    for name, r in tomo["panels"].items():
        entry = floor(r["relative_phases"], r["frequency_error"], 6)
        assert abs(entry["spacing"] - min(r["circular_spacings"])) < 1e-13
        large[name] = entry
    return dict(
        release=six["release"],
        planck_seconds=planck.PLANCK_TIME,
        level202_manifest=six["manifest_sha256"],
        level1_manifest=tomo["manifest_sha256"],
        beat_sha256=sha256(raw).hexdigest(),
        long_sha256=six["source_sha256"],
        tomography_sha256=sha256(tomo_raw).hexdigest(),
        six_lines=small,
        twenty_five_lines=large,
        targeted=detect(src, small["panel_00"]["spacing"]),
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    path = Path(__file__).with_suffix(".json")
    result = read()
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    check(result, json.loads(path.read_bytes()))
    print("Two-line floors and targeted receiver verified")
