"""Likelihoods for the same, unselected travelling records under competing clocks."""

import numpy as np
from .carrier import BETA, STEP, mix, wait


MODELS = (
    "carried",
    "disabled",
    "reversed",
    "half",
    "twice",
    "home",
    "turns",
    "attempts",
    "dephased",
)


def read(own, tag, clock="all"):
    # Contractive filters. The omitted common scalar is identical in every model.
    v = np.zeros((3, len(MODELS) - 1), complex)
    v[0] = 1
    erased = np.diag([1.0, 0.0, 0.0]).astype(complex)
    polynomial = np.eye(3, 1, dtype=complex)
    step = np.zeros(v.shape[1])
    gain = np.ones(3)
    n = away = 0
    for holder, ready, price, turn in own:
        step[7] += BETA
        if ready:
            n += 1
            away += int(holder != 0)
            gain[0] *= STEP
            step[5] += BETA if holder == 0 else 0
        else:
            gain[1:] *= wait(price)
        if turn is None:
            continue
        u = mix(*turn)
        step[:5] = BETA * n * np.array([1, 0, -1, 0.5, 2])
        step[6] = BETA
        v *= gain[:, None]
        v[1:] *= np.exp(-1j * step)
        v = u @ v
        # Every turn requires a ready answer. Remove between-score coherence
        # on ready while preserving the whole degenerate score-one plane.
        erased[0, 1:] = 0
        erased[1:, 0] = 0
        erased = u @ (erased * np.outer(gain, gain)) @ u.conj().T
        # The full carried model, replacing its phase factor by a variable z.
        # Common powers of z carry no information and can be discarded.
        polynomial *= gain[:, None]
        delay = n if clock == "all" else away
        if delay < n:
            polynomial[1:] *= np.exp(-1j * BETA * (n - delay))
        width = polynomial.shape[1]
        if np.max(abs(polynomial[1:])) == 0:
            polynomial = u @ polynomial
        else:
            padded = np.zeros((3, width + delay), complex)
            padded[0, :width] = polynomial[0]
            padded[1:, delay:] = polynomial[1:]
            polynomial = u @ padded
        step[:] = 0
        gain[:] = 1
        n = away = 0
    assert own[-1][3] is not None and n == 0
    mass = np.r_[np.sum(abs(v) ** 2, axis=0), np.trace(erased).real]
    joint = np.r_[abs(v[tag]) ** 2, erased[tag, tag].real]
    assert joint.min() > 0 and (joint <= mass * (1 + 1e-11)).all()
    coeff = polynomial[tag]
    assert (
        abs(joint[0] - abs(coeff @ np.exp(-1j * BETA * np.arange(len(coeff)))) ** 2)
        < 1e-11
    )
    return joint, mass, coeff


def compare(records):
    rows = []
    coeffs = []
    away_coeffs = []
    for own, tag, sign, moves in records:
        joint, masks, coeff = read(own, tag)
        gains = np.log(joint[0] / joint)
        marks = np.log(masks[0] / masks)
        rows.append((sign, moves, gains, marks))
        if len(coeff) > 1:
            coeffs.append(coeff)
            if moves:
                alt = read(own, tag, "away")[2]
                assert abs(abs(alt.sum()) ** 2 - joint[5]) < 1e-10
                if len(alt) > 1:
                    away_coeffs.append(alt)
    summary = {}
    for name, trial in [
        ("pooled", rows),
        ("double", [r for r in rows if r[0] > 0]),
        ("vacancy", [r for r in rows if r[0] < 0]),
        ("travelling", [r for r in rows if r[1] > 0]),
        ("stayed", [r for r in rows if r[1] == 0]),
    ]:
        if not trial:
            continue
        joint = np.sum([r[2] for r in trial], axis=0)
        masks = np.sum([r[3] for r in trial], axis=0)
        summary[name] = dict(
            trials=len(trial),
            joint=dict(zip(MODELS[1:], joint[1:].tolist(), strict=True)),
            tag_given_prefix=dict(
                zip(MODELS[1:], (joint - masks)[1:].tolist(), strict=True)
            ),
        )
    if "stayed" in summary:
        assert abs(summary["stayed"]["joint"]["home"]) < 1e-9
    assert (
        abs(summary["pooled"]["joint"]["home"] - summary["travelling"]["joint"]["home"])
        < 1e-9
    )
    return summary, coeffs, away_coeffs
