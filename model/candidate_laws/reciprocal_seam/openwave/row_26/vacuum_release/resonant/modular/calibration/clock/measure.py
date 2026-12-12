"""One owner's two-time sign tests on the isolated dressed exchange."""

import argparse
from hashlib import sha256
from itertools import permutations
import json
from math import pi, sin
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import swap_term
from ...balance.measure import source
from ...measure import WORDS, RING, preparations

HERE = Path(__file__).resolve().parent
NAMES = ("ordinary", "same_weak_light", "same_work")
CUTS = {"balanced": (0, 1, 5), "lower_reversed": (0, 1), "charge_only": (1, 2, 3)}
TIMES = (0, pi / 2, pi / 3)
EYE = np.eye(2)
S = EYE[::-1]
EPS = 1e-6


def words():
    """All six colour orders are coherent within a sharp charge word."""
    for i, w in enumerate(WORDS):
        for colours in permutations((1, 2, 3)):
            labels = (0, *colours, None, 5)
            yield tuple(labels[w.get(x, 0)] for x in RING), i


def setup():
    run, digest, P, _, _ = source()  # checks L4 archive and manifest
    raw = json.loads((HERE.parents[2] / "readings.json").read_bytes())
    f = np.exp(-np.mean(raw["calibration"]["kernel"]) / 72)
    X = np.zeros((2, 10, 10))
    for move in raw["shell"]["moves"]:
        i, j = move["start"], move["end"]
        if j is not None and i != j:
            q = abs(move["write"])
            X[{1: 0, 4: 1}[q], i, j] = f ** (q * q)
    rho = dict(preparations(X))
    return run, digest, f, P, np.stack([rho[k] for k in NAMES])


def blocks(edge, rho, f):
    """Resolve each unordered pair and its untouched spectators in the calculation.
    The apparatus reads only the sender's sign. Keep partners outside the opening.
    """
    p, q = edge, (edge + 1) % 5
    names = dict(words())
    seen = set()
    for w, index in names.items():
        if w in seen:
            continue
        t = swap_term(w[p], w[q])
        target = list(w)
        target[p], target[q] = t.left, t.right
        v = tuple(target)
        assert w != v and swap_term(v[p], v[q], t.flux).flux == 0
        seen.update((w, v))
        # Identify the two field spaces by the actual electric write.
        # Their off-diagonal contraction is the measured Gaussian visibility.
        a = np.zeros((len(rho), 2, 2), complex)
        a[:, 0, 0] = rho[:, index, index]
        if v in names:
            j = names[v]
            a[:, 1, 1] = rho[:, j, j]
            a[:, 0, 1] = rho[:, index, j] * f ** (t.flux**2)
            a[:, 1, 0] = a[:, 0, 1].conjugate()
        yield (w[p], w[q]), a / 6


def operators(labels, cut, time):
    """Return terminal effects for a sign disagreement and two signed kicks."""
    z = np.diag([1 if c in cut else -1 for c in labels])
    plus, minus = (EYE + z) / 2, (EYE - z) / 2
    h = (EYE - S) / 2 + 8 * int(0 in labels) * EYE
    u = expm(-1j * time * h)
    end = u.conj().T @ plus @ u
    flip = minus @ end @ minus + plus @ (EYE - end) @ plus
    pulse = np.stack([(EYE + sign * 1j * z) / np.sqrt(2) for sign in (1, -1)])
    return np.stack([flip, *(pulse.conj().transpose(0, 2, 1) @ end @ pulse)])


def contacts(rho, f, cut):
    """Axes: preparation, contact, exposure, outcome probability."""
    lines = []
    for edge in range(5):
        total = np.zeros((len(rho), len(TIMES), 3))
        for labels, block in blocks(edge, rho, f):
            effects = np.stack([operators(labels, cut, time) for time in TIMES])
            total += np.einsum("tkij,nji->ntk", effects, block).real
        lines.append(total)
    return np.stack(lines, axis=1)


def decode(records):
    """Use only the three probabilities at a quarter turn, on each contact."""
    flip, plus, minus = records[:, :, 1].transpose(2, 0, 1)
    a, r = 2 * flip, plus - minus
    assert (a > abs(r)).all()
    p = (1 - r / a) / 2
    beta = np.log((1 - p[0]) / p[0])
    work = (p - p[:1]).sum(1)
    response = (p - p[:1]) @ beta
    return a, r, beta, work, response


def interval(a, r):
    """Absolute input budget EPS per Born probability at a fixed hand setting."""
    assert np.min(r) >= 2 * EPS and np.min(a - r) > 4 * EPS
    p_lo = (1 - (r + 2 * EPS) / (a - 2 * EPS)) / 2
    p_hi = (1 - (r - 2 * EPS) / (a + 2 * EPS)) / 2

    def odds(p):
        return np.log((1 - p) / p)

    return {
        "beta": [float(odds(p_hi[0]).min()), float(odds(p_lo[0]).max())],
        "work": np.stack(
            [(p_lo - p_hi[:1]).sum(1), (p_hi - p_lo[:1]).sum(1)], axis=1
        ).tolist(),
    }


def survey():
    run, digest, f, _, rho = setup()
    cases = {}
    for name, cut in CUTS.items():
        x = contacts(rho, f, cut)
        a, r, beta, work, response = decode(x)
        np.testing.assert_allclose(
            x, np.repeat(x[:, :1], 5, axis=1), atol=1e-13, rtol=0
        )
        # The third setting was not used for line normalization.
        np.testing.assert_allclose(2 * x[:, :, 2, 0], a / 2, atol=1e-13, rtol=0)
        np.testing.assert_allclose(
            x[:, :, 2, 1] - x[:, :, 2, 2], r * sin(pi / 3), atol=1e-13, rtol=0
        )
        record = dict(
            positive_labels=list(cut),
            probabilities_per_edge=x[:, 0].tolist(),
            amplitude=a[0, 0],
            reference_response=r[0, 0],
            beta=beta[0],
            work=work.tolist(),
            modular_change=response.tolist(),
        )
        if name != "charge_only":
            record["bounds"] = interval(a, r)
        cases[name] = record
    beta = cases["balanced"]["beta"]
    u = beta / pi
    checks = (HERE.parent / "readings.json").read_bytes()
    assert json.loads(checks)["run"] == run
    return dict(
        run=run,
        source_sha256=digest,
        two_changes_sha256=sha256(checks).hexdigest(),
        pairs=[[a, b] for a, b in zip(RING, RING[1:] + RING[:1])],
        banks=list(NAMES),
        exposure=list(TIMES),
        hand_flip=[sin(t / 2) ** 2 for t in TIMES],
        columns=["sign_flip", "positive_after_plus", "positive_after_minus"],
        probability_budget=EPS,
        clocks=cases,
        conditional_diamond=dict(
            central_exposure=u,
            central_hand_flip=sin(u / 2) ** 2,
            uniform_exposure=2.5 * u,
            uniform_hand_flip=sin(1.25 * u) ** 2,
            measured_proper_weight=None,
        ),
    )


def rounded(x):
    if isinstance(x, dict):
        return {k: rounded(v) for k, v in x.items()}
    if isinstance(x, list):
        return [rounded(v) for v in x]
    if isinstance(x, float):
        return round(float(x), 11) + 0.0
    return x


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    answer = rounded(survey())
    if parser.parse_args().verify:
        assert answer == json.loads((HERE / "readings.json").read_bytes())
        print("Verified three contact clocks and both changes on all five edges.")
    else:
        print(json.dumps(answer, indent=2, allow_nan=False))
