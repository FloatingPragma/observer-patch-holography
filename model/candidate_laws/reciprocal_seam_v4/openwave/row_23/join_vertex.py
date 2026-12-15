"""Open the common join on the same 16-holder charge-transfer detector."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import transfer_vertex as v
from ..row_02.charged_pair import formation as m, gap

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**12
PHASES = np.array([1, -1, -1j, 1j])
DIPOLES = ((0, 0), (0, 1), (1, 0), (1, 1))
STOPS = (1, 2, 3, 4)


def contact(f, b):
    # Every exchange partner of packed and the 64 one-transfer words.
    words, fields = m.preparation(f, b)
    k = m.MIDDLE
    pairs = []
    for i in range(65):
        w, e = words[i], fields[i]
        term = m.swap_term(w[k], w[k + 1], e[k])
        other = w[:k] + (term.left, term.right) + w[k + 2 :]
        write = e[:k] + (term.flux,) + e[k + 1 :]
        if other not in words:
            words.append(other)
            fields.append(write)
        j = words.index(other)
        assert fields[j] == write
        if i < j:
            pairs.append((i, j))
    assert len(words) == 114 and len(pairs) == 50
    cost = np.sum(np.square(fields), axis=1) / m.PHASE_DENOMINATOR
    idle = np.diag(cost - cost[0])
    h = idle.copy()
    for i, j in pairs:
        h[np.ix_([i, j], [i, j])] += m.RATE * np.array([[1, -1], [-1, 1]])
    return expm(-1j * h), expm(-1j * idle)


def rates(unit, entry, launch, read):
    # Require the fourteen spectators to have the packed labels after
    # terminal routing. The final join never changes those labels.
    initial, a, b = entry
    vectors = np.stack([initial[gap.route(*x)] for x in launch], axis=1)
    sources = np.stack([vectors.copy() for _ in PHASES])
    sources[:, 1:, :] *= PHASES[:, None, None]
    out = unit @ sources
    take = 1 + np.array([8 * r + s for r, s in read])
    packed = a * out[:, 0, None, :]
    tagged = b * out[:, take, :]
    amp = packed[..., None] + tagged[..., None] * PHASES
    return np.rint(SCALE * abs(amp.transpose(1, 2, 0, 3)) ** 2).astype(np.int64)


def trial(row, layers):
    f, b = row["field"], row["bridge"]
    live, idle = contact(f, b)
    initial, release = m.flight(f, b, layers)
    np.testing.assert_allclose(initial, live[:65, 0], rtol=0, atol=1e-14)

    def panel(unit, src, dst):
        return rates(unit, (initial, live[1, 0], live[1, 1]), src, dst)

    out = {}
    for name, turn in (("join", live), ("wait", idle)):
        direct = []
        for n in STOPS:
            stop = np.linalg.matrix_power(turn, n)[:65, :65]
            r = panel(stop, DIPOLES, DIPOLES)
            direct.append(r[np.arange(4), np.arange(4)].tolist())
        five = np.linalg.matrix_power(release(1, 1), 5)
        out[name] = dict(
            direct=direct, crossed=panel(five @ stop @ five, v.ARMS, v.OTHER).tolist()
        )
    return dict(field=f, **out)


def report():
    src = json.loads(v.GAPS.read_bytes())
    layers = m.visits(m.waves.wiring(False))
    return dict(
        release=src["release"],
        manifest_sha256=src["manifest_sha256"],
        pilot_sha256=sha256(v.OUT.read_bytes()).hexdigest(),
        stops=list(STOPS),
        scale=SCALE,
        trials=[trial(r, layers) for r in src["panels"]],
    )


def extract(panel):
    # Launch harmonic +1 of the complex final contrast.
    return (PHASES.conj() @ np.array(panel) @ PHASES.conj()) / (4 * SCALE)


def local(row):
    ratio = extract(row["join"]["direct"]) / extract(row["wait"]["direct"])
    return ratio[:, [0, 3]] / ratio[:, [1]]


def mobile(row, pilot):
    b = v.matrix(pilot, "pilot")

    def unfold(name):
        return b.conj().T @ extract(row[name]["crossed"]) @ b.conj().T

    ratio = (unfold("join") / unfold("wait")).T
    return ratio * ratio[0, 0] / np.outer(ratio[:, 0], ratio[0, :])


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), separators=(",", ":")) + "\n")
