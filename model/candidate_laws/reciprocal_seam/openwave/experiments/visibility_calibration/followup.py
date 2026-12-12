"""Noise discrimination and a smaller physical acquisition."""

import json


import numpy as np
from .measure import HERE, OWNERS, N, prepare, matrices, match, maxdiff
from .infer import Inference


def smaller(x):
    # Only diagonal and pivot columns enter reconstruction.
    n = len(x)
    v = np.zeros_like(x)
    selected = []
    while True:
        r = x.diagonal() - v.diagonal()
        i = int(np.argmax(r))
        if r[i] < 1e-9:
            break
        if i in selected:
            raise ValueError("repeat pivot")
        selected.append(i)
        col = x[:, i] - v[:, i]
        v += np.outer(col, col) / r[i]
    used = n + sum(n - i - 1 for i in range(len(selected)))
    return v, selected, used


def anchored(est, ratio, ids):
    # The observations supply only this one complex ratio. The remaining
    # phase-sensitive readings are sealed until validation.
    _, z = est.response(ids, N)
    signal = -np.angle(ratio)
    unit = -np.angle(z[0, 2, 1] / z[0, 2, 0]) / est.scale
    if abs(unit) < 1e-6 or 4 * est.scale >= np.pi:
        raise ValueError("No resolved first return or no phase branch")
    scale = signal / unit
    phase = np.unwrap(np.angle(z), axis=1)
    return scale, abs(z) * np.exp(1j * phase * (scale / est.scale))


def run():
    data = json.loads((HERE / "visibility.json").read_text())
    x, y, _ = matrices(data)
    ids = [data["seams"].index(pair) for pair in OWNERS]
    sparse, active, used = smaller(x)
    est = Inference(sparse, np.trace(y), 1e-8)
    pulse, z = est.response(ids, N)
    i = int(np.argmax(x.diagonal()))
    small = Inference(sparse, y[i, i], 1e-8, single=i)
    single_pulse, single_z = small.response(ids, N)
    obs, pulses = match(z)
    # Temperature leaves the phase invariant and multiplies all log-losses.
    # Form the extra-noise control from the independent terminal bank.
    warm = Inference(1.25 * sparse, 1.25 * np.trace(y), 1e-8)
    noisy = obs * abs(obs) ** 0.25
    trace = anchored(warm, noisy[0, 2, 1] / noisy[0, 2, 0], ids)
    frozen = anchored(est, obs[0, 2, 1] / obs[0, 2, 0], ids)
    # Only the following absolute calibration uses the supplied chart.
    s, c, d = prepare()
    optical = c / np.sqrt(np.array(s.areas, float))
    update = (est.basis * (2 - 2 * np.cos(est.angles))) @ est.basis.T
    h = np.sqrt(np.trace(update) / np.sum(optical**2))
    return dict(
        pivots=active,
        first_wait_settings=used,
        unused_pairs=len(x) * (len(x) + 1) // 2 - used,
        unused_max_error=maxdiff(x, sparse),
        one_second_wait=dict(
            edge=data["seams"][i],
            settings=used + 1,
            scale=round(small.scale, 11),
            pulse_error=maxdiff(single_pulse, pulses),
            overlap_error=maxdiff(single_z, obs),
        ),
        sparse_scale=round(est.scale, 11),
        pulse_error=maxdiff(pulse, pulses),
        raw_response_error=maxdiff(z, obs),
        response_ratio_angle=round(float(-np.angle(obs[0, 2, 1] / obs[0, 2, 0])), 12),
        restored_scale=round(trace[0], 11),
        noise_factor=round(warm.scale / trace[0], 10),
        warm_corrected_error=maxdiff(trace[1], noisy),
        baseline_corrected_error=maxdiff(frozen[1], obs),
        conversion=dict(
            step=round(float(h), 11),
            action=round(float(9 * h / (2 * est.scale)), 8),
            held_spatial_operator_error=maxdiff(update, h * h * optical @ optical.T),
        ),
    )


if __name__ == "__main__":
    result = run()
    print(result)
    assert result == json.loads((HERE / "followup.json").read_text())
