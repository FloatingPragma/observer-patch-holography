"""Recompute the blinded radar exchange and its finite counting bounds."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta, binom

HERE = Path(__file__).resolve().parent
DEADLINES = (16, 32, 48, 64, 96)
CODES = (6, 8, 9)
COPIES = (8, 16, 64)
DETECTORS = ("internal", "polarimeter")
CODE_NAMES = {6: "quiet", 8: "low", 9: "high"}
TOLERANCE = 0.005 / 480


def arm(bank, direction, code, launch):
    return f"b{bank}_d{direction}_c{code}_s{launch}"


def data():
    with np.load(HERE / "native-times.npz", allow_pickle=False) as raw:
        result = {k: raw[k] for k in raw}
    assert len(result) == 24
    for d in (0, 1):
        for b, count in enumerate((2048, 4096)):
            for code in CODES:
                for a in (0, 1):
                    arr = result[arm(b, d, code, a)]
                    assert arr.shape == (count, 2) and np.all((arr >= 1) & (arr <= 97))
                assert np.all(result[arm(b, d, 6, 0)] == 97)
    return result


def exact_interval(hits, n, alpha=TOLERANCE):
    lo = beta.ppf(alpha / 2, hits, n - hits + 1) if hits else 0.0
    hi = beta.ppf(1 - alpha / 2, hits + 1, n - hits) if hits < n else 1.0
    return float(lo), float(hi)


def error(k, on, off):
    """Binomial count comparison, with a fair independent bit for equality."""
    x = np.arange(k + 1)
    return float(
        binom.pmf(x, k, on) @ (binom.sf(x, k, off) + 0.5 * binom.pmf(x, k, off))
    )


def calibration(arrays, code, detector, deadline, k):
    out, errors = [], []
    for d in (0, 1):
        ns = [
            int(np.sum(arrays[arm(0, d, code, s)][:, detector] <= deadline))
            for s in (0, 1)
        ]
        off, on = [v / 2048 for v in ns]
        (ol, oh), (pl, ph) = [exact_interval(v, 2048) for v in ns]
        band = [error(k, ph, ol), error(k, pl, oh)]
        errors.append((error(k, on, off), band))
        out.append(
            dict(
                sham_and_launch_hits=ns,
                one_leg_error=errors[-1][0],
                one_leg_error_interval=band,
                latent_pulse_probability=[max(0.0, pl - oh), ph],
            )
        )

    def two(u, v):
        return u * (1 - v) + (1 - u) * v

    corners = [two(a, b) for a in errors[0][1] for b in errors[1][1]]
    return dict(
        legs=out,
        exchange_error=two(errors[0][0], errors[1][0]),
        exchange_error_interval=[min(corners), max(corners)],
    )


def exchange(arrays, code, det, t, k):
    n = 4096 // k
    rng = np.random.default_rng(911491 + 524287 * code + 20483 * det + 311 * t + 13 * k)
    x, y, ftie, rtie, fmask, rmask = rng.integers(0, 2, (6, n), dtype=np.uint8)
    scores = []
    for d in (0, 1):
        obs = [
            (arrays[arm(1, d, code, s)][:, det].reshape(n, k) <= t).sum(1)
            for s in (0, 1)
        ]
        scores.append(obs[1] - obs[0])

    def receive(sent, score, tie):
        signed_right = np.where(sent == 1, score, -score)
        return np.where(signed_right == 0, tie, signed_right > 0).astype(np.uint8)

    middle = receive(x, scores[0], ftie)
    returned = receive(middle ^ y, scores[1], rtie)
    answer = x ^ returned
    middle_shuffled = receive(x ^ fmask, scores[0], ftie)
    null_answer = x ^ receive(middle_shuffled ^ y ^ rmask, scores[1], rtie)
    margins = [
        int(np.count_nonzero(v))
        for v in (x ^ middle, returned ^ middle ^ y, y ^ answer, y ^ null_answer)
    ]
    return dict(
        frames=n,
        forward_return_exchange_control_errors=margins,
        error_intervals=[exact_interval(v, n) for v in margins],
        bits_hex={
            name: np.packbits(v, bitorder="little").tobytes().hex()
            for name, v in (
                ("challenge", x),
                ("private_reply", y),
                ("received", middle),
                ("returned", returned),
                ("answer", answer),
                ("shuffled_answer", null_answer),
            )
        },
    )


def build():
    arrays = data()
    result = {}
    for det, name in enumerate(DETECTORS):
        for code in CODES:
            for t in DEADLINES:
                for k in COPIES:
                    label = f"{name}_{CODE_NAMES[code]}_t{t}_k{k}"
                    result[label] = dict(
                        calibration=calibration(arrays, code, det, t, k),
                        held=exchange(arrays, code, det, t, k),
                    )
    return dict(
        protocol_sha256=hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        raw_sha256={
            k: hashlib.sha256(v.tobytes()).hexdigest() for k, v in arrays.items()
        },
        trials=sum(map(len, arrays.values())),
        calibration_per_arm=2048,
        held_per_arm=4096,
        detector_names=DETECTORS,
        horizons=DEADLINES,
        error_family=480,
        family_alpha=0.005,
        bit_order="least significant first",
        results=result,
    )


def save_or_check(path, result, write):
    content = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if write:
        path.write_text(content)
    elif json.loads(content) != json.loads(path.read_bytes()):
        raise ValueError(f"Replay differs at {path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = build()
    save_or_check(HERE / "radar.json", result, args.write)
    for code in CODES:
        v = result["results"][f"internal_{CODE_NAMES[code]}_t64_k16"]
        print(
            CODE_NAMES[code],
            v["held"]["forward_return_exchange_control_errors"],
            v["calibration"]["exchange_error_interval"],
        )
