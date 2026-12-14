"""One two-seam reading predicts held radar counts on the Level 3 field."""

from itertools import permutations
import json
from math import comb
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from ..joint_field import sphere_input

OUT = Path(__file__).with_suffix(".json")
HUB = 237
RING = [236, 232, 233, 227, 228, 235]
SITES = [236, 232, 251, 257, 255, 252, 256, 240]
OWNERS = [650, 696, 690, 676, 697, 689, 698, 703, 682]
LIMIT = 3e-6
# Independent ± launch in the enabled and disabled arms.
WEIGHT = np.array([5, -5, -5, 5])


def front(a, b):
    """First two local electric differences, without the first count."""
    d = a + b
    step = comb(d, a) / 9 ** (d - 1)
    return np.array([a, b]) * step**2 / (3 * d)


def locate(reading):
    fits = [
        [a, b]
        for a in range(5)
        for b in range(5 - a)
        if a + b and np.max(abs(front(a, b) - reading)) < 3e-7
    ]
    (answer,) = fits
    return answer


def predict(u, v):
    a, b = (x - y for x, y in zip(u, v, strict=True))
    d = max(abs(a), abs(b), abs(a + b))
    multiplicity = comb(d, min(abs(a), abs(b)))
    return 2 * d, (multiplicity / (3 * 9 ** (d - 1))) ** 2


def calibrate(lap, area):
    """Unit responses of the seven local faces, then two blind-edge gains."""
    ids = [HUB, *RING]
    p = -lap[:, ids].toarray() / 3
    block = p[ids]
    for i, j in enumerate(RING):
        neighbours = {HUB, RING[i - 1], RING[(i + 1) % 6]}
        assert {k for k in ids if p[k, i + 1] > 0} == neighbours
        assert all(p[k, i + 1] == 1 / 3 for k in neighbours)
    assert np.flatnonzero(p[:, 0] > 0).tolist() == sorted(RING)
    # After a pulse on 237, compare to still-blind 257.
    assert p[257, 0] == 0
    q = p / (3 * area[:, None])
    ratio = (q[RING[:2], 0] - q[257, 0]) / p[RING[:2], 0]
    np.testing.assert_allclose(ratio, 1 / 3, rtol=0, atol=1e-12)
    return dict(flux=block.round(12).tolist(), mobility=ratio.round(12).tolist())


def radar(lap, area, i, j, spokes=(), source=(0, 0)):
    """Use the first visible electric pair and first return on the launch face."""
    q = np.zeros((len(area), 4))
    q[i] = [0.1, -0.1, 0.1, -0.1]
    p = np.zeros_like(q)
    x, y = source
    p[[236, 232, 252, 256]] = np.array([x, -x, y, -y])[:, None]
    ports = None
    for n in range(1, 9):
        p -= lap @ q / 3
        q += p / (3 * area[:, None])
        q[j, :2] += p[j, :2]
        if n == 3:
            seam = q[236] - q[232]
        if spokes and ports is None:
            diff = (q[list(spokes)] - q[i]) @ WEIGHT
            if np.max(abs(diff)) > LIMIT:
                ports = diff
                when = n
            else:
                assert np.max(abs(diff)) < 1e-12
        flux = p[i] @ WEIGHT
        if abs(flux) > LIMIT:
            if spokes:
                assert ports is not None and when == n - 1
            return n, float(flux), ports, seam if n >= 3 else None
        assert abs(flux) < 1e-12
    raise ValueError("unresolved")


def read(lap, area):
    addresses = {}
    hub = []
    for j in SITES:
        n, p, ports, _ = radar(lap, area, HUB, j, RING[:2])
        xy = locate(ports)
        addresses[j] = xy
        np.testing.assert_allclose((n, p), predict([0, 0], xy), atol=1e-12, rtol=0)
        hub.append([j, *ports.round(12).tolist(), *xy, n, round(p, 12)])
    pairs = []
    for i, j in permutations(SITES, 2):
        n, p, *_ = radar(lap, area, i, j)
        np.testing.assert_allclose(
            (n, p), predict(addresses[i], addresses[j]), atol=1e-12, rtol=0
        )
        pairs.append([i, j, n, round(p, 12)])
    return dict(hub=hub, held=pairs)


def run():
    chart, _, _, src = sphere_input.build(False)
    for owner, i in zip(OWNERS, [HUB, *SITES], strict=True):
        assert any(owner in chart.seams[k] for k in chart.curl[i])
    for i, j, observer in [
        (237, 236, 650),
        (237, 232, 650),
        (236, 232, 650),
        (252, 251, 698),
        (252, 257, 698),
        (256, 257, 703),
        (256, 255, 703),
    ]:
        (k,) = set(chart.curl[i]) & set(chart.curl[j])
        assert observer in chart.seams[k]
    incidence = csr_matrix(
        np.array(
            [[row.get(k, 0) for k in range(len(chart.seams))] for row in chart.curl]
        )
    )
    area = np.array(chart.areas, dtype=float)
    lap = (incidence @ incidence.T).tocsr()
    calibration = calibrate(lap, area)
    readings = read(lap, area)
    reverse = []
    for j, ports in [(252, (257, 251)), (256, (255, 257))]:
        n, p, xy, _ = radar(lap, area, j, HUB, ports)
        reverse.append([j, *xy.round(12).tolist(), n, round(p, 12)])
    # Read the third-count square also, with all blank trials retained.
    square = {}
    for s in (0, 1, -1):
        arms = []
        for x in (-1, 1):
            src_pair = (x, s * x) if s else (0, 0)
            for j in SITES:
                n, p, xy, seam = radar(lap, area, HUB, j, RING[:2], src_pair)
                row = readings["hub"][SITES.index(j)]
                np.testing.assert_allclose(
                    [*xy, n, p], [*row[1:3], *row[-2:]], atol=1e-12, rtol=0
                )
                if j == 252:
                    arms.append(seam.reshape(2, 2))
        square[s] = np.mean(np.square(arms), axis=(0, 2))
    # Remove just the transverse link between the two off-axis sources.
    (k,) = set(chart.curl[252]) & set(chart.curl[256])
    edge = incidence[:, [k]]
    changed = (lap - edge @ edge.T).tocsr()
    assert calibrate(changed, area) == calibration
    for j, a, b, _, _, n, p in readings["hub"]:
        m, val, xy, _ = radar(changed, area, HUB, j, RING[:2])
        np.testing.assert_allclose([*xy, m, val], [a, b, n, p], atol=1e-12, rtol=0)
    n, p, *_ = radar(changed, area, 252, 256)
    return dict(
        source=src,
        station_and_owner=list(map(list, zip([HUB, *SITES], OWNERS, strict=True))),
        ring=RING,
        calibration=calibration,
        **readings,
        reverse=reverse,
        same_opposite_excess_on_off=[
            (square[s] - square[0]).round(12).tolist() for s in (1, -1)
        ],
        removed_seam=k,
        changed_crossing=[n, round(p, 12)],
        proper_radius=None,
        lapse=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
