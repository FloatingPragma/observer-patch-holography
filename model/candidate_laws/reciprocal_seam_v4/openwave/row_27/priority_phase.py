"""Same named path, no intermediate read. Change only the reflector phase."""

import json
from pathlib import Path

import numpy as np

from ..row_26 import wide_push as w

OUT = Path(__file__).with_suffix(".json")
LENGTHS = (1, 2, 4)


def release():
    """Trace the separate lower and the unread D on the raw release."""
    v, pair = w.aligned(w.prepare(22), back=True)
    y = pair.reshape(len(v), len(v), -1)
    x = np.einsum("i,ijk->jk", v.conj(), y)
    assert np.linalg.norm(y - v[:, None, None] * x) < 1e-14
    assert np.flatnonzero(abs(v))[0] == 107
    return x / np.sqrt(1 + np.linalg.norm(x) ** 2)


def run(x, home, distance):
    """Propagate all paths, including missed sends and late or stalled markers."""
    length = 1 + 5 * distance
    lo = max(home - length, 0)
    hi = home + length + 1
    assert hi <= 107
    j = home - lo
    k = j + distance
    layers = w.calendar()[0]
    assert home in layers[0] and len(layers) == 5
    local = [tuple(i - lo for i in step if lo <= i < hi - 1) for step in layers]
    n = hi - lo
    z = x[lo:hi]
    # No 2 in the interval includes both the blank and 2 outside.
    vacant = 1 - np.linalg.norm(z) ** 2
    p1 = float(1 - np.linalg.norm(z[j]) ** 2)
    reach = j
    for t in range(length):
        if reach in local[t % 5]:
            reach += 1
        if reach == k:
            turn = t + 1
            break
    answers = []
    for phase in (1, -1):
        ref = z.copy() / np.sqrt(2)
        ref[j] = z[j]
        joint = np.zeros((n, n, z.shape[1]), complex)
        joint[:, j] = z / np.sqrt(2)
        joint[j, j] = 0
        solo = np.eye(n, dtype=complex)[j]
        measured = []
        for t in range(1, length + 1):
            u, b = w.gate(n, local[(t - 1) % 5])
            ref = u @ ref
            solo = u @ solo
            joint = (b @ joint.reshape(n * n, -1)).reshape(joint.shape)
            if t == turn:
                solo[k] *= phase
                joint[:, k] *= phase
            contrast = vacant * solo[j] + 2 * np.vdot(ref, joint[:, j])
            measured.append(contrast)
        answers.append(measured)
    plus, minus = np.array(answers)
    echo = (plus - minus) / 2
    return dict(
        sender=w.step.SITES[home],
        receiver=w.step.SITES[home + distance],
        links=distance,
        first_out=turn,
        first_back=length,
        sender_one=p1,
        early_max=float(np.max(abs(echo[:-1]))),
        xy=[[float(z.real), float(z.imag)] for z in (plus[-1], minus[-1])],
        echo=[float(echo[-1].real), float(echo[-1].imag)],
    )


def report():
    x = release()
    return dict(
        manifest=w.step.PIN,
        archive=w.step.DIGEST,
        seed=w.step.s.SEED,
        release=w.step.s.RELEASE,
        **{
            key: [run(data, home, d) for d in LENGTHS]
            for key, home, data in (
                ("clear", 0, x),
                ("blank", 71, np.zeros_like(x)),
                ("live", 71, x),
            )
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
