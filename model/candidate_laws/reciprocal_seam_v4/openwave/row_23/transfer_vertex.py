"""Read transferred charge at 1950 for two different choices of input and output."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_02.charged_pair import formation as m, gap

OUT = Path(__file__).with_suffix(".json")
GAPS = Path(gap.__file__).with_suffix(".json")
SCALE = 10**10
ENDS = ((0, 0), (1, 1))
ARMS = tuple((i, 0) for i in range(8))
OTHER = tuple((0, i) for i in range(8))


def trial(row, layers):
    f, b = row["field"], row["bridge"]
    source, release = m.flight(f, b, layers)
    read = m.terminal(b)
    assert read(source) == row["opening"]

    def ports(unit, inputs, outputs):
        initial = np.stack([source[gap.route(*x)] for x in inputs], axis=1)
        flight = unit @ initial
        p = [[read(v) for v in flight[gap.route(*y)].T] for y in outputs]
        return np.rint(SCALE * np.array(p)).astype(np.int64).tolist()

    fixed = gap.matching(f, b)
    move = release(1, 1)
    enter = np.linalg.matrix_power(move, 5)
    idle = gap.matching(f, b, active=())
    # Altered controls at the middle count only. All 15 electric prices stay.
    distance = np.add.outer(np.arange(8), np.arange(8))

    def middle(price):
        unit = enter @ (np.r_[1.0, np.exp(-1j * price.ravel())][:, None] * idle) @ enter
        return ports(unit, ARMS, OTHER)

    return dict(
        field=f,
        opening=read(source),
        held=[ports(np.linalg.matrix_power(fixed, n), ENDS, ENDS) for n in range(1, 5)],
        parked=ports(idle, ENDS, ENDS),
        pilot=ports(enter, ARMS, ARMS),
        crossed=middle(np.zeros((8, 8))),
        separate=middle((distance + 1) / 108),
        shared=middle(np.cos(distance * np.pi / 2) / 108),
    )


def report():
    raw = GAPS.read_bytes()
    data = json.loads(raw)
    layers = m.visits(m.waves.wiring(False))
    return dict(
        release=data["release"],
        manifest_sha256=data["manifest_sha256"],
        clock_sha256=sha256(raw).hexdigest(),
        holders=data["holders"],
        scale=SCALE,
        trials=[trial(p, layers) for p in data["panels"]],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), separators=(",", ":")) + "\n")


def matrix(row, name):
    def contrast(panel):
        return np.array(panel) @ np.array([1, -1, 1j, -1j])

    return contrast(row[name]) / SCALE / contrast(row["opening"])


def memory(returns):
    first = []
    for n, r in enumerate(returns):
        first.append(r - sum(returns[n - k - 1] @ u for k, u in enumerate(first)))
    return np.stack(first)


def resolve(row, name):
    cal = matrix(row, "pilot")
    arm = cal / (np.linalg.norm(cal) / np.sqrt(8))
    rotated = arm.conj().T @ matrix(row, name) @ arm.conj().T
    d = (rotated / np.outer(arm[:, 0], arm[0, :])).T
    # Cancel independent phases of each arm including the common reference.
    return -np.angle(d * d[0, 0] * np.outer(d[:, 0], d[0, :]).conj())
