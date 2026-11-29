"""Source-compressed Jordan statistic for the frozen native two-bank meter."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from matched_einstein_limit.native_common_geometry.metric_test import generate
from matched_einstein_limit.native_overlap_stress.measure import source

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def run():
    calibration = json.loads((generate.HERE / "calibration.json").read_text())
    assert calibration["tick"] == 1 / 64 and 12 in calibration["powers"]
    meter = json.loads((generate.HERE / "meter.json").read_text())
    assert (
        meter["clock_power"] == 12
        and meter["flight_appointment"] == 0.25
        and meter["charge"] == -1
    )
    state, full, _ = source()
    x = generate.decode(meter["analyzer"])
    board = generate.compact.station.iso.pairing.formation.federation(1)
    route = generate.compact.station.iso.pairing.formation.region(board)
    rows = []
    effects = []
    for parity in (0, 1):
        energy, vectors, cert = generate.eigensystem(-1, parity, board, route)
        kernel, _, tail, _ = generate.geometric_kernel(energy, 12)
        at_launch = vectors[20:24]
        receiver = vectors[144:192]
        wave = np.exp(-1j * 0.25 * energy)[:, None] * at_launch.T
        r_wave = receiver.T @ (receiver @ wave)
        c = ((at_launch.T @ x[parity]) @ at_launch) * kernel
        effect = r_wave.conj().T @ (c @ wave)
        effect = (effect + effect.conj().T) / 2
        effects.append(effect)
        maximum = float(np.max(abs(np.linalg.eigvalsh(effect))))
        old = meter["native_error_budget"][
            "native_regional_effect_operator_error_per_parity"
        ][parity]
        rows.append(
            {
                "source_effect_operator_norm_upper": maximum + old + 1e-11,
                "producer_native_operator_error_upper": old,
                "spectral_certificate": cert,
            }
        )
    effects = np.asarray(effects)
    for name, record in meter["sources"].items():
        from matched_einstein_limit.source_implication import signed_transfers

        right = signed_transfers.right_coin(state)
        left = np.trace(state.reshape(2, 2, 2, 2, 2), axis1=2, axis2=4)
        stocks = {
            "reference": state,
            "ordinary_dephased": np.stack([state.sum(axis=0) / 2] * 2),
            "collar_product": np.array([np.kron(a, right) for a in left]),
        }
        value = float(np.einsum("bij,bji->", effects, stocks[name]).real)
        expected = sum(record[str(b)]["jordan_regional_statistic"] for b in (0, 1))
        assert abs(value - expected) < 3e-11
    paths = [
        Path(__file__),
        generate.HERE / "calibration.json",
        generate.HERE / "meter.json",
        Path(generate.__file__),
        Path(source.__code__.co_filename),
    ]
    return {
        "charge": -1,
        "launch_port": 5,
        "receiving_ports": list(range(36, 48)),
        "flight": 0.25,
        "power": 12,
        "effect": generate.encode(effects),
        "sectors": rows,
        "source_hashes": {
            str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in paths
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "q_effects.json"
    if args.write:
        path.write_text(json.dumps(run(), indent=2) + "\n")
    else:
        saved = json.loads(path.read_text())
        assert all(
            hashlib.sha256((ROOT / p).read_bytes()).hexdigest() == v
            for p, v in saved["source_hashes"].items()
        )
        a = generate.decode(saved["effect"])
        assert np.max(abs(a - a.conj().transpose(0, 2, 1))) < 1e-12
        print(
            "Frozen regional statistic source effects and input-calibration bounds verified"
        )


if __name__ == "__main__":
    main()
