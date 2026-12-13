"""Independent checks of the Collider pilot and the wall-free response."""

import json

import numpy as np

from ..free_records.box import minimum, prefix, quartets
from ..free_records.probe import susceptibility
from ..tie_code.study import patterns
from . import labels, bands, replay


def test_kernel_readings():
    replay.verify(json.loads(replay.DATA.read_text()))


def test_matching_is_a_proof():
    data = json.loads((replay.HERE / "labels.json").read_text())
    saved = data.pop("matching")
    recomputed = labels.run()
    other = recomputed.pop("matching")
    assert recomputed == data
    a, b = [
        [
            np.array(prefix(w + (4 + p,))[1:]) ** 2
            for w, v in patterns(p).items()
            for _ in range(v**2)
        ]
        for p in (0, 1)
    ]
    for actions in (saved, other):
        assert sorted(j for j, _, _ in actions) == list(range(162))
        total = 0
        for x, (j, d, k) in zip(a, actions, strict=True):
            assert abs(d) == 1 and 0 <= k < 10
            # Compare at every gap index without the assignment solver.
            for i, y in enumerate(b[j]):
                rank = (i - k) % 10
                delta = int(y - x[rank if d == 1 else 9 - rank])
                assert delta >= 0
                total += delta
        assert total == 22 * 162
    assert data["pair_difference"] == [1, 0, 0, 0, 0, 0, 3, 0, 8, 0]
    assert data["ambiguity"]["joint"][1]["end"]["both_names"] == 5


def test_without_ends():
    data = json.loads((replay.HERE / "bands.json").read_text())
    header, net = bands.graph()
    assert data["source"] == header
    assert len(data["orders"]) == 8
    for row in data["orders"]:
        owners = row["owners"]
        n = len(owners)
        assert owners == bands.first(net, n)
        assert all(
            net.has_edge(a, b)
            for a, b in zip(owners, owners[1:] + owners[:1], strict=True)
        )
        k = row["lower"] - 1
        r = bands.scan(owners, k)
        for name in (
            "price",
            "rms",
            "susceptibility",
            "lowest",
            "response",
            "residual",
            "gaps",
        ):
            np.testing.assert_allclose(r[name], row[name], rtol=0, atol=1e-6)
        assert np.all(np.diff(r["residual"][: n // 2]) < 0)
        if n != 12:
            continue
        tags = list(quartets())[k]
        rows, _, _, h = replay.actual(n, tags)
        energy, z = minimum(h)
        assert abs(energy - r["price"]) < 1e-10
        f = np.array([x.field for x in rows], float)
        chi, _ = susceptibility(h, energy, z, f)
        # Fourier eigenvalues of the literal matrix of link responses.
        np.testing.assert_allclose(
            np.fft.fft(chi[0]).real, r["susceptibility"], atol=1e-8, rtol=0
        )
        for m in range(1, n + 1):
            assert abs(1 - chi[:m, :m].sum() / m - r["response"][m - 1]) < 1e-8
            b = (np.arange(n) < m).astype(float) - m / n
            if m < n:
                direct = 1 - b @ chi @ b / (b @ b)
                raw = r["response"]
                assert abs(direct - (n * raw[m - 1] - m * raw[-1]) / (n - m)) < 1e-8


def test_circulation():
    from . import circulation
    from ...runner import check
    from ..tie_code.study import signed

    data = circulation.run()
    check(data, json.loads((replay.HERE / "circulation.json").read_text()))
    for row in data["boxes"]:
        assert row["shared"] == [-1]
        n, p = row["prices"]["0"]
        assert p - n >= 22 / 108 - 1e-9
        n, p = row["prices"]["-1"]
        assert n > p
        assert abs(row["examples"][0]["minimum"] - row["examples"][1]["minimum"]) < 1e-9
        assert row["classes"][0]["cheapest"] < row["classes"][1]["cheapest"]
    a, b = labels.EXAMPLES
    assert np.array_equal(np.roll(a + (4,), 2), b)
    assert np.array_equal(
        np.roll(prefix(a + (4,))[1:], 2), np.asarray(prefix(b)[1:]) - 1
    )

    def wave(p, w):
        return {
            tuple(x for x in z if x <= 3): v // patterns(p)[w]
            for z, v in signed(p).items()
            if tuple(1 if x <= 3 else x for x in z) == w
        }

    x = wave(0, a)
    y = wave(1, b[:9])
    assert len(x) == len(y) == 48
    assert sum(amp * y.get((w[-1], *w[:-1]), 0) for w, amp in x.items()) == 24
