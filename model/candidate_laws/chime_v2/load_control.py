"""Replay four Chime II preparations and isolate what depends on the load gain."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..chime import conditioning, sphere
from . import meters

ROOT = Path(__file__).parent
OUTPUT = ROOT / "load_control.json"


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def max_abs(x):
    return float(np.max(np.abs(x)))


def audit(level):
    folder = ROOT / "records" / str(level)
    home = json.loads((folder / "home.json").read_text())
    sphere.verify(home)
    np.testing.assert_array_equal(sphere.last_pass_gain(home), home["last_pass_gain"])
    seed = 200 + level
    path = folder / "meter.npz"
    with np.load(path, allow_pickle=False) as data:
        tape = dict(data)
    original, _ = meters.acquire(home, seed)
    if original.keys() != tape.keys():
        raise ValueError("incomplete meter archive")
    discrepancy = max(max_abs(tape[key] - original[key]) for key in tape)
    if discrepancy != 0:
        raise ValueError("meter tape differs from seeded acquisition")

    # Intervene only on the displacement input. Keep the real settlement log intact.
    neutral = dict(home, last_pass_gain=[0] * len(home["faces"]))
    alternate, _ = meters.acquire(neutral, seed)
    basis = conditioning.modes(home)
    fit = meters.read(home, tape, basis)
    without = meters.read(neutral, alternate, basis)
    reversed_rates = meters.read(home, dict(tape, rate=-tape["rate"]), basis)
    np.testing.assert_array_equal(fit["cov"], without["cov"])
    np.testing.assert_array_equal(fit["cov"], reversed_rates["cov"])
    np.testing.assert_allclose(fit["late"], without["late"], atol=1e-10, rtol=0)
    if rms(tape["edge"] - alternate["edge"]) == 0 or rms(reversed_rates["late"]) <= rms(
        fit["late"]
    ):
        raise ValueError("control failed to distinguish the recorded inputs")

    return dict(
        level=level,
        load_seed=home["seed"],
        meter_seed=seed,
        load_records_sha256=home["records_sha256"],
        meter_archive_sha256=sha256(path.read_bytes()).hexdigest(),
        replay_max_abs_error=discrepancy,
        measured_late_z_rms=rms(fit["late"]),
        zero_gain_edge_difference_rms=rms(tape["edge"] - alternate["edge"]),
        zero_gain_covariance_difference_max_abs=max_abs(fit["cov"] - without["cov"]),
        zero_gain_late_z_difference_rms=rms(fit["late"] - without["late"]),
        reversed_rates_covariance_difference_max_abs=max_abs(
            fit["cov"] - reversed_rates["cov"]
        ),
        reversed_rates_late_z_rms=rms(reversed_rates["late"]),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    rows = [audit(level) for level in range(4)]
    if parser.parse_args().write:
        OUTPUT.write_text(json.dumps(rows, indent=2, allow_nan=False) + "\n")
    else:
        saved = json.loads(OUTPUT.read_text())
        for current, stored in zip(rows, saved, strict=True):
            if current.keys() != stored.keys():
                raise ValueError("control fields changed")
            for name, value in current.items():
                if isinstance(value, float):
                    np.testing.assert_allclose(
                        value, stored[name], rtol=1e-8, atol=1e-10
                    )
                elif value != stored[name]:
                    raise ValueError(f"changed {name}")
    print(json.dumps(rows, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
