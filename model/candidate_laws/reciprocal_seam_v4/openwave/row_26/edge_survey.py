"""Direct messages, echoes and later transmissions at the 27-label reference."""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from . import edge_calibration as edge, live_echo as echo

OUT = Path(__file__).with_suffix(".json")
SCALE = 10_000
UNIT = edge.src.UNIT
LEGS = ((2, 4), (4, 2))


def direction():
    """Tensor the unnormalized triple perturbation with the exterior identity."""
    grid = np.arange(27).reshape(3, 3, 3)
    eye = np.eye(27)
    p = [eye[grid.transpose(i).ravel()] for i in permutations(range(3))]
    return np.kron(np.eye(9), eye - 3 * p[5] + 3j * (p[3] - p[4]))


def discard(rho, sender):
    return sum(rho[np.ix_(ix, ix)] for ix in echo.ROWS[sender])


def phase_data(start, sender, receiver, age):
    """A separate terminal hit on each copy, for pulses +i and -i."""
    mask = np.zeros(243)
    mask[echo.ROWS[sender][0]] = 1
    ray = echo.ROWS[receiver][0]
    histories = []
    for phase in (1j, -1j):
        p = 1 + (phase - 1) * mask
        rho = start * p[:, None] * p.conj()
        hits = []
        for t in range(4 - age):
            for k in range((t + age) % 2, 4, 2):
                swap = echo.SWAPS[k]
                rho = rho + 1j * rho[swap]
                rho = (rho - 1j * rho[:, swap]) / 2
            hits.append(rho.diagonal()[ray].real.sum())
        histories.append(hits)
    return np.array(histories).T


def launches(ref):
    # Original pure trials, their unread mark and a two-sided direction.
    yield "reference", ref
    for key, sign in (("plus", 1), ("minus", -1), ("marked", 0)):
        z = np.zeros_like(ref, dtype=complex)
        z[1, 1] = z[9, 9] = 0.5
        z[1, 9] = 0.5j * sign
        z[9, 1] = -0.5j * sign
        yield key, z
    yield "up", ref + direction() / SCALE
    yield "down", ref - direction() / SCALE


def read():
    prior = json.loads(edge.OUT.read_bytes())
    _, layers = edge.src.inputs()
    a, b = layers
    g = 2 * edge.src.o.patch.prepare()[0] / 7
    ref, _ = edge.reference(g, layers)
    pack = edge.src.encode
    channels = []
    for age, (i, j) in enumerate(LEGS):
        hit = echo.tag(i, j, echo.EYE, [age, 1 - age])
        effect = echo.roundtrip(i, j, True)
        channels.append((hit, effect))
    rows = {}
    for name, rho in launches(ref):
        after = a @ rho @ a.conj().T
        survey = []
        for age, (i, j) in enumerate(LEGS):
            start = after if age else rho
            env = discard(start, i)
            direct, later = channels[age]
            survey.append(
                dict(
                    gain=pack(np.vdot(direct, env).real / (24 * 16)),
                    echo=pack(np.vdot(later, env).real / echo.UNIT),
                    phase=pack(phase_data(start, i, j, age)),
                )
            )
        env2 = discard(b @ after @ b.conj().T, 2)
        delayed = np.vdot(channels[0][0], env2).real / (24 * 16)
        hist = edge.tables(rho, layers, 1)[0, 2]
        reference = edge.target(g)
        slope = (hist - reference) @ -np.log(reference / edge.RANK)
        rows[name] = dict(survey=survey, later_gain=pack(delayed), slope=pack(slope))
    return dict(
        chart=prior["chart"],
        edge_sha256=sha256(edge.OUT.read_bytes()).hexdigest(),
        unit=UNIT,
        perturbation_denominator=SCALE,
        send_receive_age=[[481, 480, 0], [480, 481, 1]],
        phase_columns=["+i", "-i"],
        rows=rows,
        proper_volume=None,
        proper_area=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
