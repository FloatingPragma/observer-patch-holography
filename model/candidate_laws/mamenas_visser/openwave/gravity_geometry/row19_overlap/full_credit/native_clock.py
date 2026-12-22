"""Independently read ordinary clock energy from the native two-stock repair signs."""

import argparse
from hashlib import sha256
import numpy as np

from dilation import GEOMETRY, N, bound_mean, collect, input_json
from experiment import BANK, HERE, agreement, candidate, registrations, save, turns

SEED = 19190405


def signed_marks(z, modes, rng):
    p = np.abs(z @ modes.conj()) ** 2
    assert np.max(abs(p.sum(axis=1) - 1)) < 1e-12
    minus = rng.random(p.shape) < np.clip((1 - p) / 2, 0, 0.5)
    score = 2 * (minus[:, 0].astype(np.int8) - minus[:, 2].astype(np.int8))
    word = (minus * np.array([1, 2, 4])).sum(axis=1)
    return score, word


def check_swap(modes, gates):
    # Direct six-stock projective calculus on the complete 36-dimensional pair.
    swap = np.eye(36).reshape(6, 6, 6, 6).transpose(1, 0, 2, 3).reshape(36, 36)
    negative = (np.eye(36) - swap) / 2
    for source in modes.T:
        for rotation, _ in gates.values():
            z = rotation @ source
            for reference in modes.T:
                pair = np.kron(np.r_[z, [0, 0, 0]], np.r_[reference, [0, 0, 0]])
                native = candidate.probability(np.outer(pair, pair.conj()), negative)
                assert abs(native - (1 - abs(np.vdot(reference, z)) ** 2) / 2) < 1e-13


def panel(stocks, frames, modes, tags_true, clocks, epoch, arm):
    rng = np.random.default_rng([SEED, arm, epoch, 2])
    local_tags = [rng.binomial(BANK, agreement(z, z, frames)) > 192 for z in stocks]
    joint = local_tags[0] & local_tags[1]
    readings = [signed_marks(z, modes, rng) for z in stocks]
    counts = np.zeros((2, 8, 8), dtype=int)
    np.add.at(counts, (joint.astype(int), readings[0][1], readings[1][1]), 1)
    out = {
        "trials": N,
        "tagged_count": int(joint.sum()),
        "joint_mark_words": counts.tolist(),
        "scored_endpoint_errors": [
            int(np.sum(x != y)) for x, y in zip(local_tags, tags_true)
        ],
    }
    for name, mask in [("all", np.ones(N, dtype=bool)), ("tagged", joint)]:
        out[name] = [
            bound_mean(score[mask], c, 2) for (score, _), c in zip(readings, clocks)
        ]
    return out


def run():
    clock, h = input_json(GEOMETRY / "native_signal/cap-meter.json")
    clocks = clock["local_clocks"]
    frames, modes, _ = registrations()
    gates = turns()
    check_swap(modes, gates)
    ref_rng = np.random.default_rng([SEED, 2, 77])
    ref = []
    for k in range(3):
        score, words = signed_marks(np.tile(modes[:, k], (N, 1)), modes, ref_rng)
        ref.append(np.bincount(words, minlength=8).tolist())
        assert abs(score.mean() - (k - 1)) < 0.035 and np.all((words & (1 << k)) == 0)
    raw = [
        collect(arm, frames, modes, gates, clocks, seed=SEED, reader=panel)
        for arm in (0, 1)
    ]
    differences = []
    for ep in (0, 1):
        pairs = []
        for port in (0, 1):
            lower, upper = [arm[ep]["all"][port] for arm in raw]
            ci = [
                upper["ordinary_interval"][0] - lower["ordinary_interval"][1],
                upper["ordinary_interval"][1] - lower["ordinary_interval"][0],
            ]
            assert ci[0] < 0 < ci[1]
            pairs.append(
                {
                    "calibrated_delta": upper["ordinary_clock_units"]
                    - lower["ordinary_clock_units"],
                    "interval": ci,
                }
            )
            for arm in raw:
                a, b = arm[ep]["tagged"][port]["ordinary_interval"]
                assert a <= 0 <= b
        differences.append(pairs)
    return {
        "design_sha256": sha256(
            (HERE / "NATIVE_CLOCK_DESIGN.md").read_bytes()
        ).hexdigest(),
        "clock_meter_sha256": h,
        "seed": SEED,
        "histories_per_arm": N,
        "epochs": [0, 32],
        "reference_negative_word_counts_lower_middle_upper": ref,
        "word_weights_lower_middle_upper": [1, 2, 4],
        "arms": raw,
        "ordinary_signed_clock_transfer": differences,
        "joint_coverage_at_least": 0.98,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    r = run()
    save("native-clock-readings.json", r, cli.parse_args().write)
    print("Native mark late counts", [a[1]["tagged_count"] for a in r["arms"]])
    print("Native mark late energy contrasts", r["ordinary_signed_clock_transfer"][1])
