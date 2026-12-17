"""Signed transfer between two independently marked strict births.

The transmitted coefficient is a local electric record. Aperture offsets
enter the retarded arm integrals alone. The receiver has no pair geometry.
"""

import json
from math import comb, factorial, pi

import numpy as np
from scipy.special import erf, roots_laguerre

from . import birth_track as track
from . import opening
from .registration import HERE, digest

PILOT = HERE / "free_pair.json"
ORDER = 20
MODES = 2 * ORDER - 1
NODES, WEIGHTS = roots_laguerre(ORDER)
X = np.r_[0.0, 1.0, 2.0, 4.0, NODES]
ERROR = 1e-8
DIGITS = 10**11
WORDS = np.asarray(track.PAIRS)


def source(pilot):
    """Continuing flux in fixed path orientation, in units of three thirds."""
    assert pilot["upper_lower"] == WORDS.tolist()
    electric = np.array(pilot["electric_both_ends"])
    assert (electric[:, :, 0] + electric[:, :, 1] == 0).all()
    f = np.pad(electric[:, :, 0], ((0, 0), (1, 1)))
    u, v = WORDS.T
    j = f[np.arange(20), u]
    assert np.array_equal(j, f[np.arange(20), u + 1])
    assert np.array_equal(j, u - 4 * (v < u))
    return j / 3


def quadrature(a, order):
    """Evaluate causal filters on R_a with the two radicals removed.

    b is a squared cutoff, uniformly averaged on [9,16]. The quadrature
    uses the offset only to integrate the known planar response exactly
    through its singular front. The time weights depend on b and x alone.
    """
    u, w = np.polynomial.legendre.leggauss(order)
    phi = pi * (1 + u) / 4
    nodes, weights = np.polynomial.legendre.leggauss(8)
    b = (12.5 + 3.5 * nodes)[:, None]
    if a < 0 or a >= 9:
        raise ValueError("Late or missing arm")
    # v=t^2, t^2=a+(b-a)sin^2(phi), h=sqrt(b-v).
    h = np.sqrt(b - a) * np.cos(phi)
    v = a + (b - a) * np.sin(phi) ** 2
    mass = weights[:, None] * w / 4
    rate = X / (4 * 9)
    filt = np.exp(-b[..., None] * rate) + np.sqrt(pi * rate) * h[..., None] * np.exp(
        -v[..., None] * rate
    ) * erf(h[..., None] * np.sqrt(rate))
    gauss = np.einsum("ij,ijk->k", mass, filt)
    # One additional time weight, the finite second moment.
    gauss = np.r_[gauss, np.sum(mass * (2 * v - b) / 9)]
    # Self pulses only use distinct holders. Below t=1/2 the weight
    # may be set to zero since all such apertures lie further apart.
    if a == 0:
        return gauss, 0.0
    if a < 0.25:
        raise ValueError("Unresolved self arm")
    chord = float(np.sum(mass * (np.sqrt(b) - h * np.arccosh(np.sqrt(b / v))) / 3))
    return gauss, chord


def quantize(x):
    return np.rint(DIGITS * x) / DIGITS


def surface(pilot, order, reverse=False):
    # This is the entire apparatus registration. Only one arm at a time.
    pos = np.vstack([np.zeros(12), np.cumsum(pilot["signed_pilots"], axis=0)]) / 2
    arms = np.zeros((5, 5, len(X) + 1))
    echo = np.zeros((5, 5))
    for i in range(5):
        for j in range(5):
            a = float(np.square(pos[i] - pos[j]).sum())
            g = 1 + ((3 * i + 2 * j) % 5) / 4
            if reverse:
                g = 3 - g
            probe, local = quadrature(a, order)
            arms[i, j] = g * probe
            echo[i, j] = np.clip(quantize(g * local) / quantize(g * probe[0]), 0, 1)
    return arms, echo


def relay(bank, echo, current, reference=True):
    """Fixed gates. No pulse distances, pair assignments or angles to fit."""
    bank = bank[..., :-1]
    i, j = WORDS.T
    upper = bank[i[:, None, None], WORDS[None, :, :]]
    lower = bank[j[:, None, None], WORDS[None, :, :]]

    # Dimensions are source, detector, receiving mark and filter.
    def beat(level, ref):
        drive = level[:, None, None, None] * upper
        return quantize(drive + ref) ** 2 - quantize(drive - ref) ** 2

    unit = beat(np.ones(20), lower)
    gain = unit[..., :1]
    if gain.min() < 3.99:
        raise ValueError("Missing reference pilot")
    pilot = unit / gain
    z = echo[i, j]
    # Iterate the same local echo at each end. Only the upper drive
    # is varied. Keep the lower reference independent of the message.
    factors = current.copy()
    weight = np.ones((1, 20, len(X)))
    base = X[None, None, :] / 2 * z[None, :, None]
    total = np.zeros((20, 20, len(X)))
    off = None
    for n in range(MODES):
        term = beat(factors, lower if reference else 0.0) / gain
        both = (term * np.flip(pilot, axis=2)).mean(axis=2)
        if not n:
            off = both.copy()
        total += weight * both
        factors = factors * z
        weight *= base / (n + 1)
    return total, off


def moment(bank, echo, current):
    """Exact two-drive retarded moment, independent of the Gaussian bank."""
    i, j = WORDS.T
    z = echo[i, j]
    upper = bank[i[:, None, None], WORDS[None, :, :]][..., [0, -1]]
    lower = bank[j[:, None, None], WORDS[None, :, :]][..., [0, -1]]

    def expose(level):
        drive = level[:, None, None, None] * upper
        return quantize(drive + lower), quantize(drive - lower)

    def difference(pair):
        u, v = pair
        return u[..., 0] ** 2 - v[..., 0] ** 2

    den = difference(expose(np.ones(20)))
    if den.min() < 3.99:
        raise ValueError("Missing reference pilot")
    u, v = expose(current)
    offset = difference((u, v)) / den
    linear = (u[..., 0] * u[..., 1] - v[..., 0] * v[..., 1]) / den
    self_term = difference(expose(current * z)) / den
    base = (offset - 9 * linear).mean(axis=-1)
    corrected = base + 4.5 * z[None, :] * self_term.mean(axis=-1)
    return corrected, base


def simultaneous(z):
    return z[..., 4:] @ WEIGHTS


def allowances():
    # If the two ± means have error <= ERROR, tau bounds either
    # difference of squares. Both calibrated echoes have the same error.
    tau = 2 * ERROR * (8 + ERROR)
    rho = 2 * tau / (4 - tau)
    noise = 2 * (2 * rho + rho**2) + 4 * ERROR
    series = 2.0 ** (-MODES)
    quad = 1 / comb(2 * ORDER, ORDER)
    return {
        "echo_or_sign_error": ERROR,
        "contrast_error": rho,
        "moment_total": 14.5 * rho + 9 * ERROR,
        "integrated_noise": noise,
        "series_tail": series,
        "quadrature": quad,
        "integrated_total": noise + series + quad,
        "gaussian_total": float(
            np.exp(2) * (2 * rho + rho**2 + 4 * ERROR) + 2**MODES / factorial(MODES)
        ),
    }


def empirical(colour, beat, held, op, control, allow):
    # Independent stopped copies. The two homes invert their respective
    # colour calibration tables. No ordered counts enter this prediction.
    weights = []
    radii = []
    matrices = []
    order = None
    for panel, clock in zip(colour["panels"], beat["panels"], strict=True):
        assert panel["home"] == clock["home"]
        tags = track.beat.read(clock, beat)["order"]
        if weights:
            assert order == tags
        order = tags
        p, R, info = track.recover(panel, colour["shots"], order, "ignored")
        assert not info["reserve_failures"]
        weights.append(p)
        matrices.append(R)
        radii.append(2 * track.EPS * abs(R).sum())
    # Both reconstructions are used before opening direct terminal counts.
    first, second = weights
    assert max(radii) < 0.001
    predicted = first @ held @ second.T
    counts = {q["tag"]: q["ordered"] for q in colour["check"]}
    actual = np.asarray([counts[k] for k in order]) / colour["shots"]
    assert np.max(abs(actual.sum(axis=1) - 1)) < 1e-12
    for p, e in zip(weights, radii, strict=True):
        assert np.max(abs(p - actual).sum(axis=1)) <= e + 20 * track.EPS
    read = actual @ op @ actual.T
    discrepancy = abs(predicted - read)
    a, b = [x + 20 * track.EPS for x in radii]

    # Propagate each inverse through its prediction before taking
    # absolute values. This keeps cancellations in signed comparisons.
    def first_order(m, R):
        return track.EPS * (2 * abs(m @ R).sum(-1) + abs(m).sum(-1))

    bound = (
        first_order(second @ held.T, matrices[0])[None, :]
        + first_order(first @ held, matrices[1])[:, None]
        + a * b
        + allow
        + track.WAVE
    )

    assert (discrepancy < bound).all()
    controls = {}
    for name, c in control.items():
        test = abs(predicted - actual @ c @ actual.T)
        controls[name] = {
            "max": float(test.max()),
            "outside": int((test > bound).sum()),
        }
    return {
        "home": [q["home"] for q in colour["panels"]],
        "tags": order,
        "predicted": predicted.tolist(),
        "received": read.tolist(),
        "max_error": float(discrepancy.max()),
        "allowance": float(bound.max()),
        "least_signal_margin": float((abs(read) - bound).min()),
        "positive": int((read > bound).sum()),
        "negative": int((read < -bound).sum()),
        "l1_bounds": radii,
        "controls": controls,
    }


def make():
    files = [PILOT, track.SURFACE, track.COLOUR, track.beat.INPUT]
    pilot, surf, colour, beat = [json.loads(f.read_bytes()) for f in files]
    checked = opening.read()
    assert all(
        r["manifest_sha256"] == checked["manifest_sha256"]
        for r in (pilot, surf, colour, beat)
    )
    assert pilot["guide"] == surf["guide"] == opening.GUIDE
    assert pilot["opening_sha256"] == digest(opening.FILE)
    assert surf["colour_sha256"] == digest(track.COLOUR)
    assert colour["pair_clock_source_sha256"] == digest(track.beat.INPUT)
    assert beat["pair_sha256"] == digest(PILOT)
    assert colour["positions"] == WORDS.tolist()
    assert surf["width"] == 3 and surf["lags"] == [0, 2, 4]
    assert surf["sightings"] == [list(p) for p in track.born.SITES]
    j = source(pilot)
    bank, echo = surface(pilot, 48)
    slope, flat = moment(bank, echo, j)
    signal, off = relay(bank, echo, j)
    up, _ = relay(bank, echo, np.ones(20))
    reversed_sign, _ = relay(bank, echo, -j)
    blocked, _ = relay(bank, echo, j, False)
    control, _ = relay(*surface(pilot, 28, True), j)
    assert not np.any(blocked)
    allow = allowances()
    wave = simultaneous(signal)
    unit = simultaneous(up)
    # Only now open the independent material and turned response records.
    pp = track.pilot_frame()[track.LIFT]
    d = np.square(pp[:, None] - pp).sum(-1)
    look = {}
    bc = track.PAIRS.index((1, 2))
    for k in ("AD", "CE", "DE"):
        target = track.PAIRS.index(tuple("ABCDE".index(v) for v in k))
        look[k] = {
            "received": float(slope[bc, target]),
            "uncorrected": float(flat[bc, target]),
            "material_D": float(d[bc, target]),
        }
    disjoint = np.array([[not set(s).intersection(t) for t in WORDS] for s in WORDS])
    expected = j[:, None] * (1 - d)
    assert abs(expected - slope).max() < allow["moment_total"]
    ideal = j[:, None, None] * np.exp(-d[..., None] * X[1:4] / 9)
    held = track.signal(surf["probes"]["turned"][0], surf["digits"])
    assert abs(held.imag).max() <= track.WAVE
    held = held.real[np.ix_(track.LIFT, track.LIFT)]
    assert abs(held - 9 / (9 + d)).max() <= track.WAVE
    raw = track.signal(surf["probes"]["raw"][0], surf["digits"]).real[
        np.ix_(track.LIFT, track.LIFT)
    ]
    assert abs(wave - j[:, None] * held).max() < allow["integrated_total"] + track.WAVE
    assert abs(unit - held).max() < allow["integrated_total"] + track.WAVE
    assert abs(signal[:, :, 1:4] - ideal).max() < allow["gaussian_total"]
    tests = {
        "no_echo": simultaneous(off),
        "no_reference": simultaneous(blocked),
        "unturned": j[:, None] * raw,
        "absolute": abs(wave),
        "same_current_everywhere": j[:, None] * np.ones_like(wave),
    }
    independent = empirical(
        colour, beat, j[:, None] * held, wave, tests, allow["integrated_total"]
    )
    return {
        **{k: pilot[k] for k in ("manifest_sha256", "run", "release", "guide")},
        "source_sha256": {f.name: digest(f) for f in files},
        "scope": "Two independently stopped marked strict releases. Calculated planar scalar transfers and local calibrated drives. No native pulse, shared simultaneous two-birth sector or inter-mark optical lag assumed.",
        "settings": {
            "cutoff_squared": [9, 16],
            "orders": [48, 28],
            "modes": MODES,
            "laguerre": ORDER,
            "active_x": X[1:4].tolist(),
            "digits": DIGITS,
        },
        "current": j.tolist(),
        "allowance": allow,
        "two_drives": {
            "disjoint_settings": int(disjoint.sum()),
            "disjoint_live": int((disjoint & (j[:, None] != 0)).sum()),
            "BC": look,
            "max_error": float(abs(slope - expected).max()),
            "no_echo_failures": int(
                (abs(flat - expected) > allow["moment_total"]).sum()
            ),
            "received": slope.tolist(),
        },
        "operational": {
            "gaussian_error": float(abs(signal[:, :, 1:4] - ideal).max()),
            "held_error": float(abs(wave - j[:, None] * held).max()),
            "unit_error": float(abs(unit - held).max()),
            "pilot_rescaling_and_order": float(abs(wave - simultaneous(control)).max()),
            "odd_error": float(abs(signal + reversed_sign).max()),
            "blocked": float(abs(blocked).max()),
            "nonzero_signed": int(np.count_nonzero(j) * len(j)),
            "unit_response": unit.tolist(),
            "signed_response": wave.tolist(),
        },
        "independent": independent,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
