"""Two terminal comparisons with exact exclusions for earlier neutral splits."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import escape as e
from .joint_rates import replay


def tests(words, cuts, x):
    # On the last two seats positive reports are precisely ranks five and six.
    last = (words[:, 10:] == 1).all(axis=1)
    even = (np.eye(5) + e.projection()[0][-1]) / 2
    lower = x[(words[:, 10:] == 5).all(axis=1)]
    tagged = even @ x[last]
    centre = ~np.isin(cuts[:, 4], [-1, 0, 3]) | ~np.isin(cuts[:, 6], [1, 0, -3])
    return dict(centre=x[centre], lower=lower, outer=np.vstack((lower, tagged)))


def controls(chart, data):
    words, stride, codes, cuts = data
    # Balanced splits just outside the two exclusion windows.
    cases = [(47, "115100511144"), (39, "111405411105")]
    swaps, det = e.projection()
    turn = [(np.eye(5) + 1j * s) / (1 + 1j) for s in swaps]
    gates = [e.m.gate(j, data, turn) for j in range(11)]
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)
    out = []
    for start, word in cases:
        w = np.array(list(map(int, word)))
        i = codes.searchsorted(w @ stride)
        np.testing.assert_array_equal(words[i], w)
        assert cuts[i, 5] == 0
        v = np.zeros((len(words), 5, 1), complex)
        v[i, :, 0] = det
        for tick in range(start, 52):
            v *= phase[:, None, None]
            for bond in chart["layers"][tick % 4]:
                gates[bond](v)
        out.append(
            dict(
                start=start,
                word=word,
                **{
                    k: float(np.linalg.norm(z) ** 2)
                    for k, z in tests(words, cuts, v).items()
                },
            )
        )
    return out


def read(mounted=False):
    raw = Path(e.__file__).with_suffix(".json").read_bytes()
    chart = e.m.route(12, mounted)
    manifest = e.m.source(mounted)[0]["manifest_sha256"]
    assert manifest == json.loads(raw)["manifest"]
    data = e.m.sector(12)[0]
    bank = {}
    for t, words, x, *_ in e.stops(mounted, "release", (52, 64)):
        bank[str(t)] = {
            key: e.tomography(z.reshape(-1, 6))
            for key, z in tests(words, data[3], x).items()
        }
    return dict(
        **chart,
        manifest=manifest,
        escape_sha256=sha256(raw).hexdigest(),
        trillionths=bank,
        controls=controls(chart, data),
    )


verify = replay(
    "trillionths",
)


if __name__ == "__main__":
    e.cli(read, __file__, verify=verify)
