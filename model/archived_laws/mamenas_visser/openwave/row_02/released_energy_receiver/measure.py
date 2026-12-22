"""Acquire cold receiver, support and switching store records on released recoils."""

import argparse
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..cyclic_drive_work import measure as grating, program
from ..cyclic_optical_recoil import measure as optical
from ..extended_cyclic_recoil import extended
from ..gateway_optical import source
from . import brake

HERE = Path(__file__).resolve().parent
SEEDS = (227183, 227197)
STAGES = optical.STAGES
DURATION = STAGES[-1][0]
MAX_GAP = 2048
UPPER = (11, 15)


def prepare(gap, rails, misses, older):
    magnitude, direction, a, b = (
        older[key] for key in ("magnitude", "orientation", "a", "b")
    )
    m = direction * magnitude
    amp, _, _ = grating.branch(gap, magnitude, direction, a, b, "echoed", False, 1.0)
    law, output = grating.detector_law(amp, rails, misses)
    _, basis = extended.free_lines(gap, m)
    coefficients = output[:, :, 1, 1, :].copy()
    coefficients[:, 1, :] = 0.0
    released = np.einsum("hrb,rl->hrlb", coefficients, basis[:, :, 1]) * np.sqrt(
        grating.COMPLETE
    )
    arrived = (abs(released) ** 2).sum(axis=(1, 2, 3))
    np.testing.assert_allclose(
        arrived, law[:, optical.UPPER].sum(axis=1), atol=brake.TOL, rtol=0
    )
    failed = np.column_stack((law[:, :2], law[:, 2:].sum(axis=1) - arrived))
    return released, arrived, failed


@cache
def operator(gap, m, settings, duration, mode, area):
    return brake.scatter(gap, m, settings, duration, mode, area)


def laws(gap, m, settings, duration, mode, area, preparation):
    released, arrived, failed = preparation
    amp, eta = operator(gap, m, tuple(settings), duration, mode, area)
    exit_wave = np.einsum("kroli,hrib->khorlb", amp, released, optimize=True)
    exits = (abs(exit_wave) ** 2).sum(axis=-1).reshape(len(settings), len(released), 12)
    bookings = 0 if mode == "idle" else extended.PERIOD_BOOKINGS * duration
    complete = (1 - 2.0**-optical.CAP) ** bookings
    law = np.empty((len(settings), len(released), 16))
    law[..., :3] = failed
    law[..., 3] = (1 - complete) * arrived
    law[..., 4:] = complete * exits
    np.testing.assert_allclose(law.sum(axis=(1, 2)), 1.0, atol=brake.TOL, rtol=0)
    return law, eta


def search(rng, gap, m, preparation):
    scans = []
    winner = None
    for index, (duration, stride) in enumerate(STAGES):
        low, high = 0, MAX_GAP
        if winner is not None:
            radius = 2 * STAGES[index - 1][1]
            low, high = max(0, winner - radius), min(MAX_GAP, winner + radius)
        offered = range(low, high + 1, stride)
        bank, _ = laws(gap, m, offered, duration, "bare", 1.0, preparation)
        counts = np.array([optical.draw(rng, row) for row in bank.sum(axis=1)])
        completed = counts[:, 4:].sum(axis=1)
        assert np.all(completed > 0)
        winner = offered[np.argmax(counts[:, UPPER].sum(axis=1) / completed)]
        scans.append(np.column_stack((offered, counts)).tolist())
    return winner, scans


def tags(m, d):
    return [
        {
            "rung": rung,
            "line": line,
            "charge_in": 1,
            "charge_out": 1,
            "material_in": m,
            "material_out": 0 if hot else m,
            "support_in": 0,
            "support_out": m if hot else 0,
            "receiver_before": 0,
            "receiver_after": d if hot else 0,
            "switch_before": program.K0,
            "switch_after": program.K0 - (d if hot else 0),
        }
        for hot in (False, True)
        for rung in (-1, 0, 1)
        for line in (-1, 1)
    ]


def phase(level, ticks):
    return np.exp(1j * brake.UNIT * level * ticks)


def clocks(rng, gap, m, d, arrived, settled):
    return {
        "receiver": optical.frequency(
            rng, lambda t: phase(d, t) * phase(0, t).conjugate(), 1.0
        ),
        "switch_loss": optical.frequency(
            rng,
            lambda t: phase(program.K0, t) * phase(program.K0 - d, t).conjugate(),
            1.0,
        ),
        "support": optical.frequency(rng, lambda t: phase(0, t), 1.0),
        "initial": optical.material_clock(
            rng, gap, m, 1, arrived, False, bench=extended
        ),
        "settled": optical.material_clock(
            rng, gap, 0, 1, settled, False, bench=extended
        ),
    }


def windings(rng, m, arrived, cold, hot):
    """Read separate material and support translations before and after contact."""
    positions = np.arange(brake.N)
    incident = np.broadcast_to(
        np.exp(2j * np.pi * m * positions[:, None] / brake.N) / brake.N,
        (brake.N, brake.N),
    )
    transferred = incident * brake.relative_phase(m)
    readings = {}
    for name, wave, winding, admitted in (
        ("before", incident, (m, 0), arrived),
        ("cold", incident, (m, 0), cold),
        ("hot", transferred, (0, m), hot),
    ):
        for axis, port in enumerate(("material", "support")):
            quadrature = np.vdot(wave, np.roll(wave, -1, axis=axis))
            readings[f"{name}_{port}"] = {
                "winding": winding[axis],
                "quadratures": optical.signed(rng, quadrature, admitted, optical.SHOTS),
            }
    return readings


def observe(rng, gap, m, preparation, name, offered=None):
    cut = name == "cut"
    d, scan = (offered, []) if cut else search(rng, gap, m, preparation)
    panels = {}
    for mode in brake.MODES:
        law, eta = laws(gap, m, (d,), DURATION, mode, float(not cut), preparation)
        panels[mode] = law[0]
    np.testing.assert_allclose(
        panels["bare"], panels["refocused"], atol=brake.TOL, rtol=0
    )
    result = {
        "name": name,
        "m": m,
        "d": d,
        "eta": eta,
        "scan": scan,
        "tags": tags(m, d),
        "readout": {
            mode: optical.draw(rng, law).tolist() for mode, law in panels.items()
        },
    }
    if not cut:
        hot = panels["refocused"]
        arrived = float(preparation[1].sum())
        result["clocks"] = clocks(rng, gap, m, d, arrived, float(hot[:, UPPER].sum()))
        result["windings"] = windings(
            rng, m, arrived, float(hot[:, 4:10].sum()), float(hot[:, 10:].sum())
        )
    return result


def launch(rng, gap, rails, misses, previous):
    previous_arms = {
        arm["magnitude"] * arm["orientation"]: arm
        for arm in previous["arms"]
        if arm["name"] in ("zero", "moving")
    }
    arms = []
    for m in brake.MOMENTA:
        preparation = prepare(gap, rails, misses, previous_arms[m])
        arms.append(observe(rng, gap, m, preparation, "moving" if m else "standing"))
    assert m == 2
    arms.append(observe(rng, gap, 2, preparation, "cut", arms[-1]["d"]))
    return {"arms": arms}


def run():
    inputs = source.open_sources()
    held = inputs.pop("donors")
    raw = gzip.decompress((grating.HERE / "records.json.gz").read_bytes())
    previous = json.loads(raw)
    assert all(previous[key] == value for key, value in inputs.items())
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    donors = []
    for donor, old in zip(held, previous["donors"], strict=True):
        assert old["source"] == list(donor["source"])
        assert old["history"] == [list(row) for row in donor["history"]]
        stations = [
            {
                "ruler": optical.ruler(rng),
                "launches": [
                    launch(rng, donor["gap"], rails, misses, p)
                    for rails, misses, p in zip(
                        donor["launches"],
                        donor["misses"],
                        station["launches"],
                        strict=True,
                    )
                ],
            }
            for rng, station in zip(rngs, old["stations"], strict=True)
        ]
        donors.append(
            {key: old[key] for key in ("source", "cycle", "history")}
            | {"stations": stations}
        )
    return {
        **inputs,
        "prior_sha256": sha256(raw).hexdigest(),
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "K": extended.K,
        "length": optical.LENGTH,
        "cap": optical.CAP,
        "family": optical.FAMILY,
        "shots": optical.SHOTS,
        "clock_shots": optical.CLOCK_SHOTS,
        "stages": STAGES,
        "seeds": SEEDS,
        "donors": donors,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="write the independent receiver receipt"
    )
    args = parser.parse_args()
    raw = (json.dumps(run(), sort_keys=True, separators=(",", ":")) + "\n").encode()
    path = HERE / "records.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw, (
            "receiver counts differ from replay"
        )
    print(f"2 archived releases, detector receipt {sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
