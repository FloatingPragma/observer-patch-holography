"""Can the first two triples recognize a charge after the companion rejoins?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_15 import nine_meter as meter

s = meter.s
END = 18


def gram(v):
    x = v.reshape(-1, 2)
    return x.conj().T @ x


def summaries(x):
    return meter.record(
        [x[0, 0].real, x[1, 1].real, abs(x[0, 1]), np.linalg.eigvalsh(x)[0]]
    )


def detector(g):
    w = g.data[0]
    blocks = w[:, :9].reshape(-1, 3, 3)
    two = (blocks == 1).sum(2) == 2
    six = two[:, :2].all(1)
    nine = two.all(1)
    even = np.eye(5)
    for i in (0, 2, 4):
        if i == 4:
            two_even = even.copy()
        even = even @ ((np.eye(5) + g.signs[i]) / 2)
    assert np.linalg.norm(two_even - even) < 1e-12
    splits = abs(even @ meter.determinants(g)) ** 2
    np.testing.assert_allclose(
        sorted(splits.sum(0)), [0] * 6 + [0.5] * 4, atol=1e-12, rtol=0
    )

    def observe(v):
        y = v.reshape(-1, 5, 2)
        t = even @ y
        out = dict(
            all_even=summaries(gram(t)),
            layout=summaries(gram(y[nine])),
            triples=summaries(gram(t[nine])),
            excess=summaries(gram(t[nine]) - 0.5 * gram(y[nine])),
        )
        for k, name in ((4, "N"), (5, "P")):
            onset = six & ((w[:, :6] == 9 - k).sum(1) == 2)
            end = nine & (w[:, 9] == k)
            assert not (onset & nine & ~end).any()
            out[name] = dict(
                first_two=summaries(gram(t[onset])),
                terminal=summaries(gram(t[end])),
                both=summaries(gram(t[onset & end])),
            )
        return out

    return observe


def launches():
    return np.column_stack([meter.bank(k)[0] for k in (4, 5)])


def read(mounted=False):
    raw = Path(meter.__file__).with_suffix(".json").read_bytes()
    chart = s.wiring(mounted)
    old = json.loads(raw)
    assert all(old[k] == v for k, v in chart.items())
    g = s.Guide()
    ask = detector(g)
    actual = launches()
    held = actual
    gates = [g.layer(b) for b in s.LAYERS]
    parked = [g.layer(b) for b in meter.LAYERS]
    stops = []
    for j in range(END + 1):
        row = ask(actual)
        check = ask(held)
        if j <= 8:
            assert np.max(abs(np.subtract(row["all_even"], check["all_even"]))) <= 1
        if j <= 9:
            for tag in "NP":
                assert (
                    np.max(
                        abs(np.subtract(row[tag]["first_two"], check[tag]["first_two"]))
                    )
                    <= 1
                )
        stops.append(row)
        actual = gates[j % 4] @ actual
        held = parked[j % 4] @ held
    return dict(**chart, unit=s.UNIT, nine_sha256=sha256(raw).hexdigest(), stops=stops)


verify = s.replay("stops")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
