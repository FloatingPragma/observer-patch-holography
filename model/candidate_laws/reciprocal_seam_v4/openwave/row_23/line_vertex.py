"""Independent active prices from even and odd records at a single launcher."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm, polar, schur

from . import join_memory as m

OUT = Path(__file__).with_suffix(".json")
LEFT = [1951, 1949, 1941]
HOLD = [(4, 10), (5, 9), (6, 8)]  # counts before and after the tag
SHIFT = 0.12


def pulses(s, j, double):
    words = np.asarray(s.words)
    lower = words[:, s.owners.index(LEFT[j])] == 5
    sign = np.where(lower, -1, 1)
    if double:
        sign *= np.where(words[:, s.owners.index(1950)] == 5, -1, 1)
    return sign


def panel(f, double, control=False):
    s = m.sector(f)
    join = m.pulse(s, 2)
    extra = join if double else np.eye(len(join))
    send = m.route(s, 1 if double else 2)
    hit = np.asarray(s.words)[:, s.owners.index(1950)] == 5
    tag = np.where(hit[:, None], m.X, 1)
    prep = extra @ send @ (tag * (join @ s.launch())[:, None])
    if double:
        prep *= tag
    receive = send @ extra
    bright = join[s.swaps[2, 0]]

    def rates(v, j):
        # Bring the chosen output placement to j=2, including the cut writes.
        for edge in ([1, 0, 1], [0], [])[j]:
            v = v[s.swaps[edge]]
        amp = bright @ (tag * (receive @ v))
        return np.rint(m.SCALE * abs(amp) ** 2).astype(int).tolist()

    a, b = m.pulse(s, 1), m.pulse(s, 0)
    if control:
        # A changed local phase paid at the end of A and undone at exit B.
        # The cut is idle under B and is twice crossed only in the j=0 word.
        mask = np.array(s.fluxes)[:, 1] == s.fluxes[0][1] + 6
        z = np.exp(-1j * SHIFT * mask)
        a = z[:, None] * a
        b = z.conj()[:, None] * b

    def flight(v, start, duration):
        for r in range(start, start + duration):
            v = (a, b)[r % 2] @ v
        return v

    zero = [rates(flight(prep, 0, n), j) for n in range(7) for j in range(3)]
    delayed = []
    for first, last in HOLD:
        at = flight(prep, 0, first)
        signs = [np.ones(len(at)), *(pulses(s, j, double) for j in range(3))]
        bank = [rates(flight(z[:, None] * at, first, last), 2) for z in signs]
        bank.append(rates(flight(at[s.swaps[1]], first, last), 2))
        delayed.append(bank)
    return dict(field=f, training=zero, held=delayed)


def report():
    source = json.loads(m.OUT.read_bytes())
    return dict(
        release=source["release"],
        manifest_sha256=source["manifest_sha256"],
        source_sha256=sha256(m.OUT.read_bytes()).hexdigest(),
        scale=m.SCALE,
        delays=HOLD,
        active=[panel(r["field"], True) for r in source["active"]],
        pilot=[panel(r["field"], False) for r in source["pilot"]],
        shift=panel(-1, True, True),
    )


def vectors(row, double, park):
    def harmonic(data):
        return (
            np.asarray(data)
            @ (m.X.conj() ** (3 if double else 2))
            / (len(m.X) * m.SCALE)
        )

    v = harmonic(row["training"]).reshape(7, 3)
    gain = v[0, 2]
    v = v / gain / park ** np.arange(7)[:, None]
    held = harmonic(row["held"]) / gain / park**14
    return gain, v, held


def actions(v):
    # Recover the relative unitary of each visit without specifying its matrix.
    data = []
    for start in (0, 1):
        basis = v[start : start + 5 : 2].T
        out = v[start + 1 : start + 6 : 2].T
        u = polar(out @ np.linalg.inv(basis))[0]
        triangular, modes = schur(u, output="complex")
        h = (modes * (-np.angle(triangular.diagonal()))) @ modes.conj().T
        data.append(h)
    return np.stack(data)


def predict(h):
    gates = [expm(-1j * x) for x in h]
    out = []
    for first, last in HOLD:

        def run(v, start, n):
            for i in range(start, start + n):
                v = gates[i % 2] @ v
            return v

        # Columns are no pulse, three reflected placements and a full swap.
        at = run(np.eye(3)[:, 2], 0, first)
        signs = np.column_stack((np.ones(3), 1 - 2 * np.eye(3)))
        launch = np.column_stack((at[:, None] * signs, at[[1, 0, 2]]))
        out.append(run(launch, first, last)[2])
    return np.array(out)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), separators=(",", ":")) + "\n")
