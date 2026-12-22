"""Test two transitions on the same timed path and drive each with a native seam."""

import argparse
import json
import math
import numpy as np

from measure import experiment
from predict import HERE, INCIDENT, digest, gains, hand, record


def source_transition(h, rng):
    axis = h["axis"]
    positive = h["rotating"]
    basis = np.array([axis, positive, positive.conj()])
    # The probe is the second native seam at the same occupied emitter. A fresh
    # opposite-sector partner makes its two service signs fair for either input.
    drive = h["rotations"][1]
    n = 2**24
    result = []
    for j in (0, 1):
        probs = abs(basis.conj() @ (drive @ basis[j])) ** 2
        probs /= probs.sum()
        neg = int(rng.binomial(n, 0.5))
        clicks = rng.multinomial(neg, probs)
        # In a second enrolled cohort, the reference seam itself cannot switch
        # the prepared spectral label for either service sign.
        repeat = abs(basis.conj() @ (h["rotations"][0] @ basis[j])) ** 2
        assert np.isclose(repeat[j], 1) and np.max(np.delete(repeat, j)) < 1e-28
        k = 1 - j
        exp = 0.5 * probs[k]
        assert exp > 0.0002
        eps = math.sqrt(math.log(2 * 4 / 0.01) / (2 * n))
        obs = float(clicks[k] / n)
        assert abs(obs - exp) <= eps
        null = [0, 0, 0]
        null[j] = n
        result.append(
            dict(
                start_line=j,
                all_trials=n,
                active_bookings=neg,
                active_readouts=clicks.tolist(),
                idle_at_start_line=n - neg,
                switched_to_other_line=obs,
                expected_unconditional=exp,
                simultaneous_99=[obs - eps, obs + eps],
                reference_seam_control=null,
            )
        )
    return result


def run():
    path = HERE / "native-predictions.json"
    p = next(
        rec for rec in json.loads(path.read_text())["populations"] if rec["level"] == 2
    )
    e = p["selected_experiments"]["1_near_one"]
    rng = np.random.default_rng(20261129467)
    out = []
    for sector in (0, 1):
        h = hand(e["source_port"], sector)
        assert (
            gains(
                e["source_port"], e["receiver_port"], e["forward"], sector, False
            ).min()
            / 2
            >= 0.01
        )
        rec = experiment({**e, "sector": sector}, rng)
        out.append(
            dict(
                sector=sector,
                source_seams=INCIDENT[e["source_port"]][:2],
                local_transition=source_transition(h, rng),
                detectors=rec,
            )
        )
    intervals = [a["detectors"]["counts_inference"]["s_99"] for a in out]
    assert intervals[0][1] < intervals[1][0]
    return dict(native_sha256=digest(path), panels=out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    record("shared-lines.json", run(), cli.parse_args().write)
    print(
        "Verified two native transitions, sharp repetition and different spectral stretches on one path."
    )
