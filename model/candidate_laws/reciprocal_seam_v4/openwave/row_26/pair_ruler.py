"""Infer a local action from binary comparisons, then test its charge by other readings."""

from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from . import (
    mechanical_wall as wall,
    one_visit,
    response_action as binary,
    six_radii as six,
)
from ..row_27 import local_wave as wave

OUT = Path(__file__).with_suffix(".json")
IDS = 3 ** np.arange(5, -1, -1)
ALPHA = np.pi / 4
HORIZON = 8
LAYERS = (wall.A, wall.B)
STEP = 1 / 128
DENOM = 147456


def integers(x, scale):
    z = np.asarray(x) * scale
    assert np.max(abs(z - np.rint(z))) < 1e-7
    return np.rint(z).astype(int).tolist()


def match(early, late, cross, threshold=3 / 8):
    """The rows of cross are later receivers. Use no graph or schedule."""
    single = 2.25 * (1 - np.diag(cross))
    pair = single[:, None] + single[None, :] + 2.25 * (early + late - cross - cross.T)
    partner = np.arange(len(single))
    for i in np.flatnonzero(single > threshold):
        (j,) = np.flatnonzero((single > threshold) & (pair[i] < threshold))
        partner[i] = j
    if not np.array_equal(partner[partner], np.arange(len(single))):
        raise ValueError("unresolved contacts")
    edges = [(i, j) for i, j in enumerate(partner) if i < j]
    return partner, np.array([(1 - cross[i, i]) / (1 - early[i, j]) for i, j in edges])


def decode(h):
    # The preparations are stationary for each visit separately.
    early, cross = h
    partner, p = match(early, early, cross)
    return dict(
        partner=[six.PATH[j] for j in partner],
        sin_squared=np.round(p, 12).tolist(),
        cross=integers(cross, DENOM),
    )


def angles(z, order, angle=np.pi / 6):
    for j in order:
        z = np.exp(-1j * angle) * (
            np.cos(angle) * z + 1j * np.sin(angle) * z[six.SWAP[j]]
        )
    return z


def launch(sender, n):
    """Vary which holder resets. Stop without intermediate interrogation."""
    empty = np.flatnonzero(wall.WORDS[sender] == 0)
    z = np.zeros((729, 2, 243), complex)
    z[empty, :, np.arange(243)] = 1
    z[empty + IDS[sender], :, np.arange(243)] = wave.SIGNS
    stops = []
    for t in range(n + 1):
        stops.append(z[np.r_[0, IDS]])
        if t < n:
            z = wall.turn(z, LAYERS[t % 2])
    return np.array(stops).transpose(2, 0, 1, 3)


def responses():
    """One column per launch, joint scores relative to a fresh all-1 check."""
    assert wave.d.T == STEP
    arms = dict(six.launches())
    out = {k: [] for k in binary.LABELS}
    for j in range(6):
        # terminal() expects the omitted row of the initial source at SENDER.
        # Preserve the order of the other five, and all six output labels.
        perm = np.insert(np.delete(np.arange(6), j), wave.SENDER, j)
        columns = launch(j, HORIZON)
        for k in out:
            change = arms.get(k, arms["dephased"]) - arms["dephased"]
            rows = wave.terminal(columns, change[np.ix_(perm, perm)])
            out[k].append(wave.amplitude(rows, 1 / 243))
    return {k: np.stack(v, axis=-1) for k, v in out.items()}


def coefficients(h, positive=True):
    """Calibrated common sign, s=sin(g)>0. A sign reversal conjugates the pulses."""
    pairs, ratios = zip(*(match(a, a, c) for a, c in h))
    s = np.sqrt(np.mean(np.concatenate(ratios)))
    g = np.arcsin(s)
    if not positive:
        g = -g
    a, b = [six.EYE[p] for p in pairs]
    beta = np.copysign(np.pi / 2, g) - g
    first = np.exp(-1j * g) * (np.cos(g) * six.EYE + 1j * np.sin(g) * a)
    return s * (a + b), beta, first


def predict(h, n, positive=True):
    k, beta, first = coefficients(h, positive)
    z = [six.EYE, np.exp(-1j * beta) * first]
    for _ in range(2, n + 1):
        z.append(k @ z[-1] - z[-2])
    return np.exp(1j * beta * np.arange(n + 1))[:, None, None] * z


def local_charge(impulse, rho):
    """Noether density from signed impulses and the separately read input."""
    t = np.arange(len(impulse))
    z = impulse * np.exp(-1j * ALPHA * t)[:, None, None]
    w = np.exp(1j * ALPHA) * z[2:] - np.exp(-1j * ALPHA) * z[:-2]

    def pair(a, b):
        return np.sum(a.conj() * (b @ rho), axis=-1).real

    return -np.sqrt(2) * (pair(z[1:-2], w[1:]) - pair(z[2:-1], w[:-1]))


def read_source(contrast):
    """Fresh X,X and Y,X products with all four others answering 1."""
    # Two-site block in order 11,12,21,22. No change in number 0 or 2.
    change = np.zeros((6, 6), complex)
    for i, j in combinations(range(6), 2):
        block = np.zeros((4, 4), complex)
        block[1:3, 1:3] = contrast[np.ix_([j, i], [j, i])]
        for phase in wave.PHASES:
            for x, y in product(wave.SIGNS, repeat=2):
                v = np.kron([1, x * phase], [1, y]) / 2
                delta = np.vdot(v, block @ v).real
                change[i, j] += phase * x * y * delta / 2
        change[j, i] = change[i, j].conjugate()
    return change


def report():
    raw = [binary.one_arm(1, layer) for layer in LAYERS]
    pulses = responses()
    arms = dict(six.launches())
    chart = json.loads(six.OUT.read_bytes())["chart"]
    out = dict(
        chart=chart,
        parent_sha256=sha256(six.OUT.read_bytes()).hexdigest(),
        product_denominator=DENOM,
        amplitude_denominator=2**HORIZON,
        impulse_real=integers(pulses["uniform"].real, 2**HORIZON),
        impulse_imag=integers(pulses["uniform"].imag, 2**HORIZON),
        readings={},
    )
    for j, name in enumerate(binary.LABELS):
        h = [binary.arm(r, j) for r in raw]
        a = h[0][0]
        assert np.allclose(a, h[1][0], atol=1e-13, rtol=0)
        o, m, i = ((1 - 3 * a.diagonal(1)) / 2 - 1 / 3)[:3] / STEP
        profile = np.array([2 * o, 2 * o + m, o + m + i])
        contrast = STEP * (arms.get(name, arms["dephased"]) - arms["dephased"])
        recovered = read_source(contrast)
        u = pulses[name]
        density = local_charge(u, recovered) / STEP
        d = (six.RADII / 4) * (six.COUNTS @ density[0])
        error = max(
            abs(predict(h, HORIZON) - u).max(),
            abs(u - pulses["uniform"]).max(),
            abs(density - np.r_[profile, profile[::-1]]).max(),
        )
        assert error < 1e-11
        out["readings"][name] = dict(
            early=integers(a, DENOM),
            visits=[decode(v) for v in h],
            signed_input_times_1536=integers(recovered.real, 1536),
            density_per_step_times_12=integers(density[0], 12),
            moments_per_step_times_12=integers(d, 12),
            all_comparisons_within_1e_11=bool(error < 1e-11),
        )
    z = one_visit.three()[:, None] / np.sqrt(12)
    f = wall.turn(z, wall.A + wall.B)
    out["controls"] = dict(
        hold_288=decode(binary.one_arm(1, wall.HELD)[0]),
        angle_pi_over_six=decode(binary.one_arm(1, wall.A, turn=angles)[0]),
        three_marker_score=round(wall.score(z), 12),
        three_marker_polynomial=round(
            float(2 - 2 * ((1 - 1j) * np.vdot(z, f)).real), 12
        ),
    )
    return out


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
