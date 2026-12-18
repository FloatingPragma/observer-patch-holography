"""Paired-clock transport test using only pulse words, local counts and recorded positions."""

from hashlib import sha256
import json
from pathlib import Path
import argparse

import numpy as np

from . import relay, pulse
from ..chime import ticks, memory

HERE = Path(__file__).parent
AGES = np.array([18, 22, 26, 30, 34])
SHIFT = 2 * np.sqrt(6)
LABELS = (
    ((0, 0), (1, 4), 1),
    ((0, 0), (4, 1), -1),
    ((2, 3), (5, 6), 1),
    ((3, 2), (6, 5), -1),
)


def _extract(log, raw):
    if raw["home_sha"].item() != log["records_sha256"]:
        raise ValueError("different settlement")
    ticks.verify(raw, memory.settings(log["level"])[1], 40, len(log["faces"]))
    launch = int(raw["launch"]) if "launch" in raw else 0
    positions = raw["position"].astype(float)
    sites = raw["sites"].ravel()
    signs = raw["signs"].astype(float)
    scale = float(raw["amplitude"])
    if (
        len(np.unique(sites)) != 14
        or signs.shape != (16, 14)
        or not np.all(abs(signs) == 1)
    ):
        raise ValueError("wrong pulse design")
    np.testing.assert_array_equal(signs.sum(0), np.zeros(14))
    np.testing.assert_array_equal(signs.T @ signs, 16 * np.eye(14))
    W = np.stack([relay.weight(log, int(c)) for c in sites], axis=1)
    supports = (abs(W) > 0).reshape(len(W), 2, 7).any(-1)
    if np.any(supports.all(-1)):
        raise ValueError("patch apertures overlap")
    np.testing.assert_allclose(W.sum(0), 1)

    # Sign-decode after removing the pre-pulse baseline as for the relay.
    def decode(y):
        return np.sum((y - y[launch]) * signs[None], axis=1).reshape(41, 2, 7) / (
            16 * scale
        )

    smooth = positions @ W
    # The balanced unused word is orthogonal to every launch and the constant.
    spare = (
        np.linalg.svd(np.column_stack([np.ones(16), signs]), full_matrices=True)[0][
            :, -1
        ]
        * 4
    )
    null = ((smooth - smooth[launch]) * spare[None, :, None]).sum(1) / (16 * scale)
    return decode(smooth), decode(positions[:, :, sites]), null


def _response(g, addresses, offset=0.0, wrong=False):
    """Two local signed responses before pairing. No age-dependent amplitude correction."""
    clock = np.arange(len(g))
    t1 = AGES - offset
    t2 = AGES + (-offset if wrong else offset)
    if min(t1.min(), t2.min()) < 0 or max(t1.max(), t2.max()) > clock[-1]:
        raise ValueError("extrapolation disallowed")
    return np.stack(
        [
            np.interp(t1, clock, g[:, 0, addresses[0]]),
            np.interp(t2, clock, g[:, 1, addresses[1]]),
        ]
    )


def _transport(g):
    same, split, bad = [], [], []
    for pair, alternatives, orientation in LABELS:
        same.append(_response(g, pair))
        split.append(_response(g, alternatives, orientation * SHIFT))
        bad.append(_response(g, alternatives, orientation * SHIFT, True))
    same, split, bad = map(np.array, [same, split, bad])
    if any(x.min() <= 0 for x in (same, split, bad)):
        raise ArithmeticError("nonpositive rate on the transport menu")

    def period(answers):
        return np.mean(1 / answers, axis=1)

    def errors(delta):
        return dict(
            rms=float(np.sqrt(np.mean(delta**2))),
            max_abs=float(abs(delta).max()),
            relative=delta.tolist(),
        )

    reference = period(same)
    transverse = reference[0] / reference[2:]
    distortion = (np.sqrt(18) / AGES) ** 2
    # Only the clock rates are inputs to this test. Alternative lapse comes last.
    return dict(
        periods=reference.tolist(),
        split_periods=period(split).tolist(),
        spread=errors(period(split) / reference - 1),
        wrong_split=errors(period(bad) / reference - 1),
        rate_average=errors(same.mean(1) / split.mean(1) - 1),
        transverse_rate_ratio=transverse.tolist(),
        common_calibration=errors(transverse - 1),
        gain_one=errors(transverse - (1 + distortion)),
        late_to_early_period=float(reference[0, -1] / reference[0, 0]),
    )


def read(log, path):
    with np.load(path) as raw:
        smooth, local, null = _extract(log, raw)
        sites = raw["sites"].tolist()
    sample = np.vstack([_response(local, q, d * SHIFT) for _, q, d in LABELS])
    return dict(
        payload_sha256=sha256(path.read_bytes()).hexdigest(),
        sites=sites,
        sampled_local_nonpositive=int(np.sum(sample <= 0)),
        sampled_local_total=int(sample.size),
        unused_word_rms=float(np.sqrt(np.mean(null[AGES] ** 2))),
        response_rms=float(np.sqrt(np.mean(smooth[AGES] ** 2))),
        signed_response=smooth.tolist(),
        **_transport(smooth),
    )


def _forecast(log, sites):
    """A second calculation after decoding, from noiseless impulse transfers."""
    responses = [
        pulse.analytic(log, int(c), 40) @ relay.weight(log, int(c))
        for c in np.array(sites).ravel()
    ]
    return np.stack(responses, axis=1).reshape(41, 2, 7)


def _paired_periods(rates):
    if rates.min() <= 0:
        raise ValueError("nonpositive clock")
    return np.array(
        [
            0.5 / rates[:, 0, a] + 0.5 / rates[:, 1, b]
            for a, b in ((0, 0), (2, 3), (3, 2))
        ]
    )


def _calibration(log, repeated):
    """Use one-count responses at the actual launch ages as local time standards."""
    starts = [10, 16, 22]
    short, terminal, hashes = [], [], {}
    for t in starts:
        path = HERE / "paired_data" / f"launch{t}.npz"
        with np.load(path) as raw:
            if int(raw["launch"]) != t or raw["sites"].tolist() != repeated["sites"]:
                raise ValueError("launch or address mismatch")
            g, _, _ = _extract(log, raw)
        short.append(g[t + 1])
        terminal.append(g[40])
        hashes[path.name] = sha256(path.read_bytes()).hexdigest()
    short = np.array(short)
    terminal = np.array(terminal)
    opening = np.array(repeated["signed_response"])[starts]
    shifted = np.array(repeated["signed_response"])[40 - np.array(starts)]
    time_shift = terminal / shifted - 1

    def rates(values, delays):
        paired = _paired_periods(values / short)
        ratios = paired[:, [0]] / paired
        ideal = delays[0] / np.asarray(delays)
        transverse = paired[0] / paired[1:]
        return dict(
            periods=paired.tolist(),
            relative_rates=ratios.tolist(),
            inverse_delay=ideal.tolist(),
            relative_rms=float(np.sqrt(np.mean((ratios[:, 1:] / ideal[1:] - 1) ** 2))),
            transverse_ratio=transverse.tolist(),
            transverse_rms=float(np.sqrt(np.mean((transverse - 1) ** 2))),
        )

    return dict(
        payloads=hashes,
        launch=starts,
        short=short.tolist(),
        terminal=terminal.tolist(),
        short_min=float(short.min()),
        short_max=float(short.max()),
        time_translation_rms=float(np.sqrt(np.mean(time_shift**2))),
        time_translation_max=float(np.max(abs(time_shift))),
        opening_clock=rates(opening, starts),
        equal_lags=rates(shifted, 40 - np.array(starts)),
        terminal_clock=rates(terminal, 40 - np.array(starts)),
    )


def audit():
    log = json.loads((HERE / "pulse_data" / "home.json").read_text())
    records = {
        name: read(log, HERE / "paired_data" / f"{name}.npz")
        for name in ("primary", "repeat")
    }
    if records["primary"]["sites"] != records["repeat"]["sites"]:
        raise ValueError("sites changed")
    prediction = _transport(_forecast(log, records["primary"]["sites"]))
    for panel in records.values():
        difference = (
            np.array(panel["spread"]["relative"]) - prediction["spread"]["relative"]
        )
        panel["spread_forecast_rms"] = float(np.sqrt(np.mean(difference**2)))
    return dict(
        ages=AGES.tolist(),
        shift=float(SHIFT),
        **records,
        noiseless=prediction,
        calibration=_calibration(log, records["repeat"]),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = json.dumps(audit(), allow_nan=False, indent=2) + "\n"
    if args.write:
        folder = HERE / "clock_data"
        folder.mkdir(exist_ok=True)
        (folder / "transport.json").write_text(report)
    print(report, end="")
