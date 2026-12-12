"""Does the identified part of the packet reach the next address?"""

from . import measure as M, motion, certify
import json
import numpy as np
from .read import reduce

FILE = M.HERE / "transfer.json"


def observe(data, lines):
    w, flux, connected, start, H, T, *_ = data
    first, source, C, valid = motion.compact_data(data)
    first = first & valid
    q = (flux - np.roll(flux, 1, axis=1))[first, :8] / 3
    shells = q[:, 3::-1] + q[:, 4:]
    moments = shells @ (np.arange(4) + 0.5) ** 2
    a, e0, _ = lines[0]
    b, e1, _ = lines[1]
    origin = connected & (start == 0)
    cross = np.vdot(b, np.repeat(origin, 5) * a)
    b = b * (cross / abs(cross))

    def select(v):
        return v.reshape(-1, 5)[first] @ C

    bins = []
    for wave in (a, b):
        weights = np.sum(abs(select(wave)) ** 2, axis=1)
        bins.append(
            dict(
                probability=10 * sum(weights),
                shells=(weights @ shells / sum(weights)).tolist(),
                second_moment=weights @ moments / sum(weights),
            )
        )
    panels = []
    for t in [0, 250000, 500000, 1000000]:
        packet = (a + b * np.exp(-1j * (e1 - e0) * t)) / np.sqrt(2)
        accepted = []
        for j in range(10):
            accepted.append(float(np.sum(abs(select(packet)) ** 2)))
            packet = T.T @ packet
        panels.append(
            dict(
                actions=t,
                peak=int(np.argmax(accepted)),
                joint=accepted,
                other=1 - sum(accepted),
            )
        )
    return dict(bins=bins, panels=panels)


if __name__ == "__main__":
    import sys

    if not __debug__:
        raise SystemExit("Enable assertions")
    data = M.build(46)
    sector = M.orbits(data, 46)
    lines = [M.line(data, sector, k) for k in range(2)]
    for k, line in enumerate(lines):
        certify.proof(data, line, k)
    result = reduce(observe(data, lines))
    if "--write" in sys.argv:
        with FILE.open("x") as f:
            f.write(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(FILE.read_bytes())
    print(result)
