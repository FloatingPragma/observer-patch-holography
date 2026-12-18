"""Test the opening ensemble on every available Arc mode and every active pass."""

import json
from pathlib import Path

import numpy as np

from ..randomness import binned, thermal
from . import arc_memory, bands, law, receive

STEP = 2.0**-arc_memory.DIGITS


def reports(log, tape, system):
    """All modes, including the pinned uniform oscillator. No frequency selection."""
    k, v, B = system
    unit = (B @ v) / np.sqrt(k)
    pin1, rates, pin2, pulse = np.moveaxis(tape["rate"], -1, 0)
    gains = receive.loads(log, tape)
    y = np.column_stack(((tape["lo"] + tape["hi"]) / 2, pin1)) @ unit
    z = np.column_stack((tape["close"], pin2)) @ unit
    drive = (gains @ B[: gains.shape[1]] + pulse) @ v
    return k, y, z, rates @ v, drive


def sufficient(k, y, z, p, drive):
    """Whiten the instrument noise, then estimate the two opening coordinates."""
    if not len(p):
        return np.empty(0), np.empty(0)
    if np.any(k <= 0) or law.H != thermal.H:
        raise ValueError("requires full pin and calibrated step")
    # The base reader reserves its first slot for a rate-only mode. Pad that
    # slot with zeros and discard it, keeping both true Arc quadratures.
    info, rhs = thermal.information(
        np.r_[0, k], y, z, np.pad(p, ((0, 0), (1, 0))), drive, law.S
    )
    eig, frame = np.linalg.eigh(info[1:])
    if not np.all(eig > 0):
        raise ValueError("unresolved opening")
    noise = 1 / eig.ravel()
    estimate = (rhs[1:, None, :] @ frame).ravel() * noise
    return noise, estimate


def rounded(tape):
    # Bin only pointers. The prescribed binary drive is a separate exact label.
    data = binned.rounded(
        dict(tape, rate=tape["rate"][:, :, :3]), arc_memory.RANGE, STEP, law.S
    )
    data["rate"] = np.concatenate((data["rate"], tape["rate"][:, :, 3:]), axis=2)
    return data


def pooled(parts):
    return thermal.summarize(*(np.concatenate(a) for a in zip(*parts, strict=True)))


def run():
    rows, all_modes, common, first, bins = [], [], [], [], []
    error2 = 0.0
    faces = None
    for level, seed in law.RUNS:
        log, tape, pair = receive.both(seed)
        if log["faces"] != faces:
            faces = log["faces"]
            system = bands.modes(bands.chart(faces))
        k, y, z, p, d = reports(log, tape, system)
        noise, u = sufficient(k, y, z, p, d)
        all_modes.append((noise, u))
        common.append((noise[:2], u[:2]))
        first.append(sufficient(k, y[:1], z[:1], p[:1], d[:1]))
        bins.append(sufficient(*reports(log, rounded(tape), system)))
        error2 += law.S * (STEP / 2) ** 2 * 2 * (tape["lo"].size + 2 * p.size)
        rows.append(
            dict(
                level=level,
                seed=seed,
                passes=len(p),
                receipts=pair,
                opening_nonsingles=sum(x != 1 for x in log["initial_loads"]),
                common_noise=noise[:2].tolist(),
                first_expected_nats=thermal.summarize(*first[-1])[
                    "expected_log_nominal_over_hotter"
                ],
                **thermal.summarize(noise, u),
            )
        )
    n, u = (np.concatenate(a) for a in zip(*bins, strict=True))
    controls = []
    err = float(np.sqrt(error2))
    for v in (0.5, thermal.V, thermal.HOT):
        norm = float(np.linalg.norm(u / np.sqrt(v + n)))
        controls.append(
            dict(
                variance=float(v),
                pivot=norm**2,
                compatible_analog=[max(0, norm - err) ** 2, (norm + err) ** 2],
            )
        )
    return dict(
        rows=rows,
        pooled=pooled(all_modes),
        first_pass=pooled(first),
        common=pooled(common),
        rounding=dict(step=STEP, norm_change_bound=err, controls=controls),
    )


if __name__ == "__main__":
    result = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    for row in result["rows"]:
        print(row["seed"], row["interval95"], row["log_nominal_over_hotter"])
    for key in ("pooled", "first_pass", "common", "rounding"):
        print(key, result[key])
