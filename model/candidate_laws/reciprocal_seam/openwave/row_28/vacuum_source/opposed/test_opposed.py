"""Controls on the inverse meter and the locality needed to read a uniform mode."""

from fractions import Fraction as Q
import json

from . import read


def test_opposite_phases():
    saved = json.loads((read.HERE / "record.json").read_text())
    assert read.record() == saved
    assert saved["chart_weight"] == "160"
    assert (
        len({s["parked_sha256"] for r in saved["profiles"] for s in r["comparisons"]})
        == 8
    )
    # The original detector distinguishes a chart with a different physical input.
    check = json.loads((read.loop.HERE / "record.json").read_text())["level2"]
    assert (
        check[0]["record_hash"]
        == saved["profiles"][0]["comparisons"][0]["difference_sha256"]
    )
    assert [p["area"] for p in check] == ["160", "317/2"]


def test_locality_directed_and_hidden_uniform_mode():
    c, _, _ = read.front.chart()
    masks = list(read.profiles(c))
    one = [Q(1)] * c.faces
    W = sum(c.areas)

    def pair(g, f, local, hidden=0, asymmetric=False):
        # Units of π. The local potential integrates to local.
        z = sum(x * y for x, y in zip(read.drive(c, f), read.drive(c, g), strict=True))
        z += local * read.mean_sum(c, [x * y for x, y in zip(f, g, strict=True)]) / W
        if asymmetric:
            for (i, _), (j, _) in c.sides:
                z += (i + 1) * (g[i] * f[j] - g[j] * f[i])
        return z + hidden * read.mean_sum(c, f) * read.mean_sum(c, g) / W**2

    for a in (False, True):
        for target in (-8, 0, 4):
            assert (
                sum(pair(g, f, target, asymmetric=a) for _, _, f, g in masks) == target
            )
    # A nonlocal constant projector changes only the inaccessible uniform reading.
    assert pair(one, one, 0, -8) == -8
    assert sum(pair(g, f, 0, -8) for _, _, f, g in masks) == 0
    # Also verify the exact two-mask identity for every directed neighbouring pair.
    for (i, _), (j, _) in c.sides:
        for u, v in ((i, j), (j, i), (i, i), (j, j)):
            assert sum(g[u] * f[v] for _, _, f, g in masks) == 1


def test_directional_inputs_independent_of_response():
    c, _, _ = read.front.chart()
    for _, _, f, g in read.profiles(c):
        e = read.drive(c, g)
        # Independent rational replay of the first six steps.
        actual = read.signal(c, e, f, 6)
        wanted = []
        for _ in range(7):
            wanted.append(read.loop.dot(c.curl[read.RIM], e))
            e, f = read.move(c, e, f)
        assert actual == wanted
