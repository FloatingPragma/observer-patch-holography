"""Align matched crossings and subtract the mean across openings exactly."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

C = run_path(str(Path(__file__).resolve().parents[1] / "check.py"))
R = C["RINGS"]
B = C["BOOKS"]


def score(q):
    # Rows are different openings of the experiment. All share the same
    # detector and restriction to a common range of crossing ordinals.
    n, length = q.shape
    assert length >= 9
    d = np.diff(q)
    left = 2 * d[:, :-7] - d[:, 2:-5]
    right = 2 * d[:, 7:] - d[:, 5:-2]
    raw = -int((left * right).sum())
    mean = -int(left.sum(axis=0) @ right.sum(axis=0))
    connected = n * raw - mean
    # A second calculation. Constant offsets at each mark cancel between
    # copies before taking a difference or forming a reflected product.
    i, j = np.triu_indices(n, 1)
    pairs = q[i] - q[j]
    w = np.lib.stride_tricks.sliding_window_view(pairs, 9, axis=1)
    v = np.array([-2, 2, 1, -1, 0, 0, 0, 0, 0])
    assert int(((w @ v) * (w @ v[::-1])).sum()) == connected
    # Diagnostic selected after checking the forecast. Use the parent
    # matrix on these same windows, now with the common trend removed.
    z = np.lib.stride_tricks.sliding_window_view(d, 8, axis=1)
    before, after = z[:, :, 3::-1], z[:, :, 4:]
    g = before.sum(axis=0).T @ after.sum(axis=0) - n * (
        before.reshape(-1, 4).T @ after.reshape(-1, 4)
    )
    v = np.array([0, -1, 0, 2])
    assert int(v @ g @ v) == connected
    return (n * (length - 8), n * raw, mean, connected), g + g.T


def panel(data, seeds, native=False):
    loops, contacts = R["rings"]({int(k): v for k, v in data["near"].items()})
    by_contact = defaultdict(list)
    for s in seeds:
        sites = R["native"](data, s) if native else B["unpack"](data, s)
        tr = R["currents"](sites, loops)
        clocks, arrivals, _ = C["dates"](sites)
        for (a, b), (x, y) in contacts.items():
            for u, r in ((a, b), (b, a)):
                ticks = clocks[r][arrivals[r, u]]
                assert ticks[0] > 0 and np.all(np.diff(ticks) > 0)
                q = tr[x, r] ** 2 + tr[y, r] ** 2
                by_contact[u, r].append(q[ticks - 1])
    assert len(by_contact) == 204
    totals = np.zeros((2, 2, 4), dtype=np.int64)
    forms = np.zeros((2, 2, 4, 4), dtype=np.int64)
    for (u, r), trials in by_contact.items():
        length = min(map(len, trials))
        q = np.stack([t[:length] for t in trials])
        k = length // 4
        assert q.shape == (len(seeds), length)
        side = int(r < u)
        for cut, t in enumerate((q, q[:, k:-k])):
            counts, matrix = score(t)
            totals[side, cut] += counts
            forms[side, cut] += matrix
    print(len(seeds), "openings, rows up then down, full then middle")
    print(totals.tolist())
    for side in range(2):
        for cut in range(2):
            m = forms[side, cut]
            print(side, cut, C["witness"](m), m.diagonal() // 2)
            assert C["witness"](m) is not None
            if m[3, 3] >= 0:
                assert seeds[0] == 2027010108 and side == 0 and cut == 1
                v = np.array([0, 1, -2, 0])
                assert int(v @ m @ v) == -2 * 66952
                print(m)
            if not cut:
                assert m[3, 3] < 0
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    data = B["read"]()
    expected = [
        [
            [[100236, -607356, -273756, -333600], [48192, -218388, -70217, -148171]],
            [[99972, -469596, -103265, -366331], [47784, -217296, -23434, -193862]],
        ],
        [
            [[132896, -1155568, -242745, -912823], [63744, -139096, -84435, -54661]],
            [[132592, -811696, -69387, -742309], [63472, -691808, -71803, -620005]],
        ],
        [
            [[133200, -1544992, -200898, -1344094], [63968, -451832, -65548, -386284]],
            [[132864, -1517824, -230883, -1286941], [63504, -798328, -101530, -696798]],
        ],
        [
            [[133088, -125376, -128955, 3579], [63904, 186816, 3662, 183154]],
            [[132760, -1081504, -220901, -860603], [63608, -630344, -72118, -558226]],
        ],
    ]
    assert panel(data, (2942, *B["TRAIN"])).tolist() == expected[0]
    assert panel(data, B["HELD"]).tolist() == expected[1]
    if "--native" in sys.argv:
        for k, first in enumerate((2027010100, 2027010108), 2):
            counts = panel(data, range(first, first + 8), True)
            assert counts.tolist() == expected[k]
