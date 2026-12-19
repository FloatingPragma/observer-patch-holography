"""Read the signed reports. No hidden simulator trajectory is loaded or redrawn."""

from hashlib import sha256
import json
from pathlib import Path
import platform

import numpy as np

from . import ticks
from . import (
    clock,
    comparisons,
    conditioning,
    delivery,
    memory,
    observations,
    reduced,
    sharp,
    sky,
    sphere,
)

ROOT = Path(__file__).parent / "records"


def get(path):
    return json.loads(path.read_text())


def decode_ports(raw):
    t = raw["tomography"]
    rates = np.array(t["plus_counts"]) / t["shots_per_setting"]
    muted = rates.copy()
    muted[11] = np.array(t["muted_port_11_counts"]) / t["shots_per_setting"]

    def least(table):
        contrast = table[..., 0] - table[..., 1]
        return float(
            np.linalg.svd(contrast[..., 0] - contrast[..., 1], compute_uv=False)[-1]
        )

    error = 48 * np.sqrt(
        np.log(2 * (rates.size + rates[11].size) / 0.001) / (2 * t["shots_per_setting"])
    )
    assert least(muted) < error < least(rates)
    return dict(
        least=least(rates),
        muted=least(muted),
        simultaneous_error=float(error),
        algebra=raw["algebra"],
        sharp=raw["records"],
    )


def decode_level(folder):
    log = get(folder / "home.json")
    sphere.verify(log)
    with np.load(folder / "monitor.npz") as data:
        raw = dict(data)
    received, tape, receipt = delivery.audit(log, raw)
    last = len(log["faces"]) - 1
    other = delivery.audit(log, raw, last)[2]
    assert other["payload_sha256"] == receipt["payload_sha256"]
    del raw
    with np.load(folder / "ticks.npz") as seq:
        receipt["counts"] = ticks.verify(
            seq, len(tape["edge"]), int(tape["lag"]), last + 1
        )
    basis = conditioning.modes(received)
    primary = observations.primary(received, tape, basis)
    off = dict(tape, late=np.load(folder / "muted.npy"))
    muted = observations.primary(received, off, basis)
    k, V, B = basis
    _, (a, b, c), _ = conditioning.condition(received, tape, basis)
    lag = int(tape["lag"])
    u, v = observations.responses(k, lag)
    w = np.sqrt(k * (1 - memory.H**2 * k / 4))
    target = u / (2 * w)
    finite_sym = u * a + v * c
    finite = dict(
        lowest_symmetrized=float(finite_sym[0]),
        symmetrized_ratio=float(target @ finite_sym / (target @ target)),
    )
    with np.load(folder / "receiver.npz") as extra:
        packets = extra["reports"]
        assert int(extra["lag"]) == lag
        extra_analysis = observations.analyze_trials(packets, basis, lag)
    arms = dict(
        first=extra_analysis,
        noisy_composites=observations.wick(packets),
        exact_finite_circuit=finite,
    )
    if received["level"] in (1, 2):
        with np.load(folder / "confirmation.npz") as more:
            assert int(more["lag"]) == lag
            fresh = more["reports"]
            arms["fresh"] = observations.analyze_trials(fresh, basis, lag)
            arms["pooled"] = observations.analyze_trials(
                np.concatenate([packets, fresh]), basis, lag
            )
    if received["level"] == 1:
        with np.load(folder / "sharp.npz") as pair:
            arms["sharp_composites"] = sharp.decode(pair)
    # The sign readings are calibrated on this same monitor transcript.
    spin = get(folder / "clock.json")
    echoed = get(folder / "sky.json")
    port = get(folder / "ports.json")
    assert (
        spin["source"]
        == echoed["source_sha256"]
        == log["records_sha256"]
        == port["settlement"]["records_sha256"]
    )
    gates = np.asarray(memory.reports_at_gates(received, tape), dtype="<f8")
    assert sha256(gates.tobytes()).hexdigest() == spin["gate_sha256"]
    assert np.array_equal(gates[:20], spin["reports"])
    readings = clock.decode(spin)
    return dict(
        level=received["level"],
        homes=last + 1,
        passes=log["passes"],
        final_flag=log["stop_flags"][-1],
        comparisons=(last + 1) * log["comparisons_per_observer"] // 2,
        strict=log["strict_repairs"],
        frozen_surplus_pairs=log["control"]["unresolved_pairs"],
        deliveries=[receipt, other],
        ports=decode_ports(port),
        primary=primary,
        followups=arms,
        muted_scores=muted["terminal_scores"],
        reduced=reduced.audit(log, tape, basis),
        spin=readings,
        sky=sky.decode(echoed),
        coincidence=comparisons.compare(get(folder / "tags.json"), readings),
    )


def hashes(root):
    return {
        p.relative_to(root).as_posix(): sha256(p.read_bytes()).hexdigest()
        for p in sorted(root.rglob("*"))
        if p.is_file() and p.suffix in (".json", ".npz", ".npy")
    }


def run(root=ROOT):
    return dict(
        law="Chime",
        levels=[decode_level(root / str(i)) for i in range(4)],
        phase_calibration=comparisons.phase(),
        payloads=hashes(root),
    )


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--write",
        action="store_true",
        help="replace the local analysis and receipt hashes",
    )
    args = p.parse_args()
    output = ROOT.parent / "results.json"
    if not args.write and hashes(ROOT) != get(output)["payloads"]:
        raise ValueError("changed raw records")
    result = run()
    if args.write:
        result["environment"] = dict(
            python=platform.python_version(), numpy=np.__version__
        )
        output.write_text(
            json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n"
        )
    for row in result["levels"]:
        print(
            row["homes"],
            "homes, passes",
            row["passes"],
            "vacuum bound",
            round(row["primary"]["calculation"]["relative_covariance_bound"], 6),
            "kick response",
            row["followups"]["first"]["response_ratio"],
            "tag misses",
            row["coincidence"]["beyond_three_se"],
            "/9",
        )
