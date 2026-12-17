"""Common reception tests for two opposed apertures and a crossed aperture."""

import json
from itertools import combinations
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..sky import sky as s
from ..skytime import clock

HERE = Path(__file__).resolve().parent
SEED = 202612171241
PAIRS = 2**20
TRIALS = 2**22
WORDS = (("0010100010110", "01000100010"), ("", "0010"))
RAYS = (("Z", 1), ("Z", -1), ("X", 1), ("Y", 1))
PAIRS4 = list(combinations(range(4), 2))


def filter_matrix(words):
    # Both mirror triples use their near seat as the input and return seat.
    a, c = words
    word = tuple(1 - int(t) for t in a) + tuple(3 + int(t) for t in c)
    mirror = s.product(word)[2:4, 2:4]
    # An equivalent sequential implementation leaves DB out of every
    # helper check. After each CHJ word check both helpers empty.
    left = s.product((2, 2) + tuple(3 + int(t) for t in a) + (2, 2))[2:4, 2:4]
    right = s.product(tuple(3 + int(t) for t in c))[2:4, 2:4]
    phase = (left @ right)[0, 0] / mirror[0, 0]
    assert abs(abs(phase) - 1) < 1e-12
    assert np.max(abs(left @ right - phase * mirror)) < 1e-12
    return left @ right


def optics(words):
    plus = filter_matrix(words)
    minus = filter_matrix(words[::-1])
    turn = s.product((2,))[2:4, 2:4]
    cross = turn @ plus @ turn.conj().T
    gain = abs(np.linalg.det(plus))
    assert np.max(abs(minus @ plus - (minus @ plus)[0, 0] * s.EYE)) < 1e-12
    assert abs(abs((minus @ plus)[0, 0]) - gain) < 1e-12
    # Reference lets an independent fraction through irrespective of the ray.
    return {"neutral": sqrt(gain) * s.EYE, "plus": plus, "minus": minus, "cross": cross}


def responses(k, inside):
    out = []
    for axis, sign in RAYS:
        v = k @ s.prepare(axis, sign)[2:4]
        rates = []
        for j in s.AXES:
            p = [float(np.vdot(v, e @ v).real) for e in s.effects(inside, j)]
            rates.append(np.clip(p, 0.0, 1.0))
        out.append(rates)
    return np.array(out)


def directions(means):
    radii = np.linalg.norm(means, axis=1)
    return radii, means / radii[:, None]


def chord(u):
    return 1 - u @ u.T


def compare(first, second, angles=None):
    # Three rays determine the scale factors, a fourth and its remaining
    # chords are held. No brightness or tick rate in this step.
    r, a = directions(first)
    s0, b = directions(second)
    ca, cb = chord(a), chord(b)
    left = ca * r[:, None] * r
    right = cb * s0[:, None] * s0
    if angles is not None:
        ca, cb = (chord(directions(v)[1]) for v in angles)
    h = [ca[i, j] / cb[i, j] for i, j in PAIRS4]
    d0 = sqrt(h[0] * h[1] / h[3])
    d = np.array([d0, h[0] / d0, h[1] / d0, h[2] / d0])
    # The actual radius of the second observer is used only in the checks.
    return {
        "angular_factors": d.tolist(),
        "predicted": (d * r).tolist(),
        "measured": s0.tolist(),
        "held_chord_residual": max(
            abs(cb[i, j] * d[i] * d[j] - ca[i, j]) for i, j in PAIRS4[4:]
        ),
        "max_radius_error": float(max(abs(d * r - s0))),
        "max_null_product_error": float(abs(left - right).max()),
    }


def draw(p, brightness, rng):
    # Per independently prepared input keep the two signs on a detected
    # ray, two signs on a substitute, and BD. q = 1/2.
    rate = p * brightness
    spare = np.maximum(0.0, 1 - rate.sum(axis=-1, keepdims=True)) / 2
    raw = np.concatenate([rate, spare, spare, np.ones_like(spare)], axis=-1) / 2
    obs = rng.multinomial(TRIALS, raw)
    net = obs[:, :, [0, 2]].sum(axis=-1) - obs[:, :, [1, 3]].sum(axis=-1)
    measured = net / (TRIALS - obs[:, :, 4])
    return measured, obs


def written(pair, m, inside, rng, acceptance=1.0):
    # Draw the actual longitudinal outcomes, including every substituted
    # answer. The radial prediction plays no part in this clock.
    p = m * pair
    rejected = int(rng.negative_binomial(2 * PAIRS, acceptance))
    missed = int(rng.negative_binomial(2 * PAIRS + rejected, 0.5))
    substitutes = max(0.0, 1.0 - p.sum())
    types = rng.choice(4, size=(PAIRS, 2), p=[*p, substitutes / 2, substitutes / 2])
    j = 0 if inside else 2
    fresh = abs(s.product((j,))[j, j : j + 2]) ** 2
    assert abs(fresh - 0.5).max() < 1e-12
    z = types % 2 == 0
    t = rng.random(z.shape) < fresh[(~z).astype(int)]
    ticks, neq, short = clock.ticks(z, t)
    a = sqrt((1 - (p[0] - p[1]) ** 2) / 2)
    excess = (1 - a) ** 2 / (2 * a)
    sd = sqrt((PAIRS * a + excess) * (1 - a) / a)
    assert abs(ticks - PAIRS * a) < 8 * sd + excess
    return {
        "BD": missed,
        "rejected_AC": rejected,
        "longitudinal": np.bincount(types.ravel(), minlength=4).tolist(),
        "second_plus": int(t.sum()),
        "disagree": neq,
        "memoryless": short,
        "ticks": ticks,
        "lapse": sqrt(2) * ticks / PAIRS,
        "sd_bound": float(sd),
    }


def controls(k):
    out = []
    for n, r in ((1, 0.25), (-1, 0.75), (-1, 0.875)):
        amp2 = abs(np.diag(k)) ** 2
        weight = amp2 * np.array([(1 + n * r) / 2, (1 - n * r) / 2])
        angle_ratio = sqrt(amp2[0] / amp2[1]) ** n
        observed = (weight[0] - weight[1]) / weight.sum()
        out.append(
            {
                "incident_z": n * r,
                "same_ray_z": n * r * angle_ratio,
                "accepted_z": observed,
                "admission": float(weight.sum()),
            }
        )
    return out


def visible(k, gain):
    # Independent visibility at r=3/4, along both senses and transverse.
    # A same-slice event has zero time component before the boost.
    p = responses(k, True)[:, 2].sum(axis=1)
    gamma = (p[0] + p[1]) / (2 * gain)
    answer = []
    for (axis, sign), prob in zip(RAYS, p, strict=True):
        ray = 0.75 * prob / gain
        same = 0.75 * (gamma if axis == "Z" else 1.0)
        answer.append(
            {
                "axis": axis,
                "sign": sign,
                "pass": float(prob),
                "ray": float(ray),
                "past_visible": bool(ray < 1),
                "simultaneous_radius": float(same),
                "slice_visible": bool(same < 1),
            }
        )
    return answer


def bank(words, rng):
    systems = optics(words)
    g = abs(np.linalg.det(systems["plus"]))
    # Three quarter brightness for all four directions makes even the
    # unit-transmission face interior. The reference count is held.
    m = 0.75
    raw = {}
    exact = {}
    samples = {}
    bearings = {}
    for name, k in systems.items():
        inside = name in ("plus", "cross")
        p = responses(k, inside)
        assert abs(p - responses(k, not inside)).max() < 1e-12
        e = m * (p[:, :, 0] - p[:, :, 1])
        v, counts = draw(p, m, rng)
        assert abs(v - e).max() < 0.004
        calibration, extra = draw(p, 1.0, rng)
        bearings[name] = calibration
        raw[name] = {
            "counts": counts.tolist(),
            "means": v.tolist(),
            "bright_counts": extra.tolist(),
        }
        exact[name], samples[name] = e, v
    comparisons = {}
    for x, y in (("neutral", "plus"), ("minus", "plus"), ("plus", "cross")):
        check = compare(exact[x], exact[y])
        assert (
            max(
                check[j]
                for j in (
                    "max_radius_error",
                    "max_null_product_error",
                    "held_chord_residual",
                )
            )
            < 1e-11
        )
        sample = compare(samples[x], samples[y], (bearings[x], bearings[y]))
        comparisons[f"{x}_to_{y}"] = {"exact": check, "sample": sample}
    p = responses(systems["plus"], True)
    # Reverse pulse tested on separate copies.
    back = responses(systems["minus"] @ systems["plus"], False)
    assert abs(back.sum(axis=-1) - g**2).max() < 1e-12
    reverse = rng.binomial(TRIALS, back[:, 2].sum(axis=-1))
    # Retain a sharp mark at AC before either pulse. The X and Y lamps
    # then have identical detection rates with different ideal directions.
    marked = abs(systems["plus"]) ** 2
    assert abs(marked[0, 1]) + abs(marked[1, 0]) < 1e-13
    control = (p[0] + p[1]) / 2
    # Removing the label makes the balanced mixture and a dark
    # trial indistinguishable at the input to a sign-only channel.
    unlit = 0.5 * np.ones(2)
    tagged = (1 - m) * unlit + m * (control[2] + (1 - control[2].sum()) * unlit)
    assert abs(tagged[0] - tagged[1]) > 0.25
    assert np.max(abs(control[2] - p[2, 2])) < 1e-12
    assert np.max(abs(control[2] - p[3, 2])) < 1e-12
    # Positive Z clock check with independently calibrated bright fraction.
    level = 0.25 / g
    assert 0 < level <= 1
    reference = written(responses(systems["neutral"], False)[0, 2], level, False, rng)
    receiver = written(p[0, 2], level, True, rng)
    direct = controls(systems["plus"])
    mixture = (5 * p[0, 2] + 3 * p[1, 2]) / 8
    assert abs(mixture.sum() - direct[0]["admission"]) < 1e-12
    admitted = written(mixture / mixture.sum(), 1, True, rng, float(mixture.sum()))
    nmin = min(
        TRIALS - max(c[4] for row in block[key] for c in row)
        for block in raw.values()
        for key in ("bright_counts", "counts")
    )
    radius_bound = sqrt(6 * log(2 * 192 / 1e-6) / nmin)
    doppler = comparisons["neutral_to_plus"]["sample"]["angular_factors"][0]
    predicted_clock = sqrt(1 - doppler**2 * (1 - reference["lapse"] ** 2))
    # The two mirror receivers have equal loss normalization. Neither
    # requires a neutral reference aperture for the following comparison.
    near = written(p[0, 2], m, True, rng)
    far = written(responses(systems["minus"], False)[0, 2], m, False, rng)
    factor = comparisons["minus_to_plus"]["sample"]["angular_factors"][0]
    predicted_far = sqrt(1 - (1 - near["lapse"] ** 2) / factor**2)
    return {
        "words": words,
        "visibility_3_4": visible(systems["plus"], g),
        "mirror_clock": {
            "from_DB": near,
            "to_AC": far,
            "predicted_lapse": predicted_far,
        },
        "min_AC": int(nmin),
        "radius_bound": radius_bound,
        "null_product_bound": 8 * radius_bound + 4 * radius_bound**2,
        "opposed_tag_mean": float(tagged[0] - tagged[1]),
        "gain": g,
        "brightness": m,
        "double_survival": reverse.tolist(),
        "gain_from_double": sqrt(float(reverse.mean()) / TRIALS),
        "survey": raw,
        "comparisons": comparisons,
        "marked_X_and_Y": control.tolist(),
        "mixed_control": direct,
        "clock": {
            "brightness": level,
            "predicted_lapse": predicted_clock,
            "baseline": reference,
            "observer_DB": receiver,
            "accepted_only": admitted,
            "held_ratio_squared": (admitted["ticks"] / receiver["ticks"]) ** 2,
        },
    }


def run():
    rng = np.random.default_rng(SEED)
    rec = s.registration()
    s.pulse_checks()
    # A helper hit is recoverable by a sharp read and full transfers.
    for i in (4, 5):
        route = tuple(j for j in range(i - 1, 1, -1) for _ in range(2))
        assert abs(abs(s.product(route)[2, i]) - 1) < 1e-12
    assert abs(abs(s.product((2,))[2, 2]) ** 2 - 0.5) < 1e-12
    return {
        "manifest": rec["manifest"],
        "extract": rec["extract"],
        "homes": rec["homes"],
        "seed": SEED,
        "trials": TRIALS,
        "pairs": PAIRS,
        "banks": [bank(w, rng) for w in WORDS],
    }


if __name__ == "__main__":
    (HERE / "result.json").write_text(json.dumps(run(), indent=2) + "\n")
