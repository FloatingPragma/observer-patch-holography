"""Reconstruct every compact-to-compact amplitude on the measured charged guide."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser.openwave.observer_metrology.electron_inertia import __main__ as motion


HERE = Path(__file__).resolve().parent
WIDTH = 64
STOPS = (64, 4096)
SHOTS = 2**32
SEEDS = (742073, 742079)
TAIL = 0.01 / (2 * 192)


def impulse(coin, ticks):
    """Kernel from both inputs. Each two-tick step shifts the X eigenrails by ±2."""
    wave = np.eye(2, dtype=complex)[None, :, :]
    for _ in range(ticks // 2):
        incoming = coin @ wave
        forward = (incoming[:, 0] + incoming[:, 1]) / 2
        backward = (incoming[:, 0] - incoming[:, 1]) / 2
        moved = np.zeros((len(wave) + 1, 2, 2), complex)
        moved[1:, 0] += forward
        moved[1:, 1] += forward
        moved[:-1, 0] += backward
        moved[:-1, 1] -= backward
        wave = coin @ moved
    dense = np.zeros((2 * ticks + 1, 2, 2), complex)
    dense[::4] = wave
    return dense


def restricted(kernel, width):
    tick = (len(kernel) - 1) // 2
    offsets = np.subtract.outer(np.arange(width), np.arange(width))
    matrix = np.zeros((width, width, 2, 2), complex)
    ok = abs(offsets) <= tick
    matrix[ok] = kernel[tick + offsets[ok]]
    return matrix.transpose(0, 2, 1, 3).reshape(2*width, 2*width)


def smooth_flight(kernel, width):
    tick = (len(kernel) - 1) // 2
    envelope = np.sin(np.pi * (np.arange(width) + 1) / (width + 1))
    envelope /= np.linalg.norm(envelope)
    out = np.zeros((len(kernel) + width - 1, 2, 2), complex)
    for j, amp in enumerate(envelope):
        out[j:j+len(kernel)] += amp * kernel
    probabilities = np.sum(abs(out)**2, axis=(1, 2)) / 2
    if abs(probabilities.sum() - 1) > 2e-10:
        raise ArithmeticError("The compact packet lost conditional probability")
    x = np.arange(len(out)) - tick
    windows = [float(probabilities[(x >= start) & (x < start+width)].sum())
               for start in (0, -tick, tick)]
    return windows + [max(0.0, 1 - sum(windows))]


def bank(rng, likelihood, survival):
    p = np.array(likelihood)
    counts = rng.multinomial(SHOTS, np.r_[survival * p / p.sum(), 1-survival])
    k, n = int(counts[0]), int(sum(counts[:-1]))
    lo = 0 if k == 0 else beta.ppf(TAIL, k, n-k+1)
    hi = 1 if k == n else beta.isf(TAIL, k+1, n-k)
    return {"counts": counts.tolist(), "same_interval": [math.floor(lo*1e12)/1e12, math.ceil(hi*1e12)/1e12]}


def run():
    sources, clocks, _, tags = motion.inputs()
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    results = {}
    for name in ("L13", "independent_charts"):
        z = sources[name][64]["terminal"]
        coin = np.diag([z, z.conjugate()]) / abs(z)
        cases = []
        for tick in STOPS:
            kernel = impulse(coin, tick)
            strength = np.linalg.svd(restricted(kernel, WIDTH), compute_uv=False)[0] ** 2
            bound = min(1.0, (2*tick*abs(np.sin(np.angle(z)/2))) ** 2)
            smooth = smooth_flight(kernel, WIDTH)
            if not smooth[0] <= strength + 1e-14 or strength > bound + 1e-14:
                raise ArithmeticError("Compact-packet checks disagree")
            controls = {"charged_guide": smooth, "phase_zero": [0., .5, .5, 0.],
                        "parked": [1., 0., 0., 0.]}
            labs = [{arm: bank(rng, probs, min(1., abs(z)**(2*tick))) for arm, probs in controls.items()}
                    for rng in rngs]
            cases.append({"tick": tick, "opportunities": [motion.stop(clock, tick) for clock in clocks],
                          "max_return_probability_numeric": float(f"{strength:.12g}"),
                          "analytic_upper": math.ceil(bound * 1e12) / 1e12, "labs": labs})
        results[name] = cases
    return {"schema": "mv.ow02.compact-packet.v1", "source_tags_terminal_middle": list(tags),
            "protocol_sha256": sha256((HERE/"PROTOCOL.md").read_bytes()).hexdigest(),
            "source_reading_sha256": sha256((HERE.parent/"results.json").read_bytes()).hexdigest(),
            "window": WIDTH, "starts_per_bank": SHOTS, "simultaneous_confidence": .99,
            "seeds": list(SEEDS), "count_order": ["launch window","left front","right front","other","refusal"],
            "charts": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "results.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif json.loads(path.read_bytes()) != result:
        raise SystemExit("The compact-packet comparison differs from replay")
    print("Verified all compact-input return bounds and 24 two-reader packet-release banks.")


if __name__ == "__main__":
    main()
