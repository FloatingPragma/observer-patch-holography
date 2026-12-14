"""Remove the measured flight between all eleven encounters on the signed guide."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..threshold_readout import pair_vertex_return as pair

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
N = 24
R = 0.5
PITCHES = (1, 1j, -1)
PORT = 1  # 32–35
EYE = np.eye(11)


def guide(cut=False):
    """Suppress only direct encounters at 14–32 in the changed-rule control."""
    s, ids, _, chart = pair.p.setup()
    order = np.argsort(chart["priorities"], kind="stable")
    x, y = np.triu_indices(12, 1)
    ix = np.r_[ids[x, y], ids[y, x]]
    v = np.zeros((66, 11), complex)
    u = np.eye(132)
    for layer in s.layers:
        prefix = u[:66, :66] + u[:66, 66:]
        for k in order[list(layer)]:
            v[:, k] = prefix[(x == k) & (y == k + 1)][0].conj()
        h = s._generator(layer)[np.ix_(ix, ix)] - 11 / 108 * np.eye(132)
        if cut and 0 in order[list(layer)]:
            for i, j in ((0, 66), (66, 0)):
                h[i, i] += h[i, j]
                h[i, j] = 0
        u = expm(-1j * h) @ u
    w = (u[:66, :66] + u[:66, 66:]) @ v
    return u, v, w


def tapes(u, v, w):
    """Fresh symmetric or reversed inputs W. Count every loss through the sorter."""
    symmetric = np.vstack([w, w]) / np.sqrt(2)
    hidden = np.vstack([np.zeros_like(w), w])
    g, k = [], []
    for _ in range(N):
        g.append(v.conj().T @ (symmetric[:66] + symmetric[66:]) / np.sqrt(2))
        k.append(v.conj().T @ hidden[66:])
        symmetric = u @ symmetric
        hidden = u @ hidden
        hidden[:66] = 0
    return np.asarray(g), np.asarray(k)


def pack(x):
    return np.rint(UNIT * np.asarray(x)).astype(int).tolist()


def record(tape, phase):
    """Mean signed quadratures. Random stop n with probability proportional to R**n."""
    prob = R ** np.arange(N)
    prob /= prob.sum()
    amp = phase ** np.arange(N)[:, None, None] * tape
    scores = []
    for q in (1, -1j):
        delta = (abs(1 + q * amp) ** 2 - abs(1 - q * amp) ** 2) / 4
        scores.append(np.sum(prob[:, None, None] * delta, axis=0))
    return pack(scores)


def matrix(scores):
    x, y = np.array(scores) / UNIT
    return (x + 1j * y) * (1 - R**N) / (1 - R)


def holdout(u, v, w, phase):
    """A separate launch in the other order. Extract its first returns coherently."""
    wave = np.r_[v[:, PORT], np.zeros(66)]
    bins = []
    for _ in range(N + 1):
        wave = u @ wave
        bins.append(w[:, PORT].conj() @ wave[:66])
        wave[:66] = 0
    weights = (R * phase) ** np.arange(N + 1)
    return pack(abs(weights @ bins) ** 2 / np.linalg.norm(weights) ** 2)


def residual(g, k, z):
    return (np.linalg.inv(k) - np.linalg.inv(g)) / z


def forecast(g, beta, z, single=False):
    """Uses only the symmetric flights and one direct exchange calibration."""
    if single:
        g = np.diag(np.diag(g))
    k = np.linalg.solve(EYE + z * beta * g, g)
    amp = 1 - beta + z * beta**2 * k[PORT, PORT]
    return abs(amp) ** 2 * (1 - R**2) / (1 - R ** (2 * N + 2))


def experiment(cut):
    u, v, w = guide(cut)
    g, k = tapes(u, v, w)
    beta = w[:, PORT].conj() @ u[66:, :66] @ v[:, PORT]
    return dict(
        swap=pack([beta.real, beta.imag]),
        symmetric=[record(g, phase) for phase in PITCHES],
        reversed=[record(k, phase) for phase in PITCHES],
        held=[holdout(u, v, w, phase) for phase in PITCHES],
    )


def read():
    source = Path(pair.__file__).with_suffix(".json").read_bytes()
    chart = json.loads(source)
    return dict(
        previous_sha256=sha256(source).hexdigest(),
        manifest_sha256=chart["manifest_sha256"],
        holders=chart["holders"],
        unit=UNIT,
        stops=N,
        radius=R,
        quarter_turns=[0, 1, 2],
        native=experiment(False),
        cut=experiment(True),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), separators=(",", ":")) + "\n")
