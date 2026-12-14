"""Separate a central signal from correlations invisible to local triples."""

from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import numpy as np
from . import six_radii as s

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
T = 1 / 128
AMP = 945 / 1024


def pack(v):
    return np.rint(UNIT * np.asarray(v)).astype(np.int64).tolist()


def shared():
    # Four-colour weights before normalizing the fifteen subsets.
    digits = np.indices((3,) * 6).reshape(6, -1)
    z = np.array([1, -1, 0])[digits]
    return sum(z[list(S)].prod(0) for S in combinations(range(6), 4))


def diagonal(op, d):
    """Mean C across d contacts for every incident colour word of length d.
    Exchangeable input makes all the off-path visits on fresh sites invisible.
    The receiver sees the summed diagonal blocks of the transfer amplitude.
    """
    n = 3**d
    paths = np.eye(3 * n, dtype=complex)
    grid = np.arange(3 * n).reshape((3,) * (d + 1))
    for j in range(d):
        paths = (paths + 1j * paths[grid.swapaxes(j, j + 1).ravel()]) / (1 + 1j)
    total = np.einsum("xjjy->xy", paths.reshape(n, 3, 3, n))
    eff = (total.conj().T @ total - np.eye(n)) / 8
    return np.trace(eff @ op).real


def separate(delta):
    a, b, c, d = delta
    raw = s.recover(delta[:3])
    prediction = (-93 * a + 38 * b + 36 * c) / 336
    extra = (d - prediction) * 28 / 67
    return raw, extra, s.recover([a, b, c - extra])


def read():
    p = shared()
    weights = (1 + AMP * p / 15) / 729
    base = np.array([2.0 ** (-d) for d in range(2, 6)])
    measured = np.array(
        [diagonal(np.diag(weights.reshape(3**d, -1).sum(1)), d) for d in range(2, 6)]
    )
    cases = dict(s.launches())
    core = cases["inner"] - cases["dephased"]
    source = base + T * np.array(
        [np.trace(core @ s.tag(d, 0)).real for d in range(2, 6)]
    )
    trial = {}
    for label, c in dict(
        blank=base, core=source, shared=measured, half=(measured + source) / 2
    ).items():
        raw, extra, corrected = separate(c - base)
        trial[label] = dict(
            hit=pack(1 / 3 + 2 * c / 3),
            contrast=pack(c),
            three=pack(raw),
            excess_at_four=pack(extra),
            four=pack(corrected),
        )
    return dict(
        chart=json.loads(s.OUT.read_bytes())["chart"],
        calibration_sha256=sha256(s.OUT.read_bytes()).hexdigest(),
        unit=UNIT,
        senders=list(s.PATH[2:]),
        receiver=288,
        counts=[2, 3, 4, 5],
        amplitude=AMP,
        core_fraction=T,
        blank_hit=pack(1 / 3),
        trials=trial,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
