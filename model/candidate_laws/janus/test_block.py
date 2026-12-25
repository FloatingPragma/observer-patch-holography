"""An opening-only preparation, a literal override and a calibrated request."""

from itertools import product
import json
from math import log, prod, sqrt
from pathlib import Path

from . import block, law, network


def test_replacement_is_a_measure_preserving_relabelling():
    for q in network.ports:
        assert {block.swap_axis(q, u) for u in network.ports} == set(network.ports)
        for u in network.ports:
            assert law.weight(q, u) == law.weight(1, block.swap_axis(q, u))
    # With a literal override the original request is unobserved, hence
    # the pole is uniform. Compute both first signs on every bin.
    assert sum(network.side(0, u) * network.side(1, u) for u in network.ports) == 4
    for u in network.ports:
        assert tuple(
            map(sum, zip(*(law.weight(q, u) for q in network.ports), strict=True))
        ) == (40, 0)


def test_separate_probes_reveal_a_pair():
    g = 1 / sqrt(5)

    def mass(bits, pattern):
        return (
            sum(
                prod(
                    (1 + g * s * x * y) / 2 for x, y in zip(pattern, bits, strict=True)
                )
                for s in (-1, 1)
            )
            / 2
        )

    distance = (
        sum(
            abs(mass(b, (1, 1, -1, -1)) - mass(b, (1, -1, 1, -1)))
            for b in product((1, -1), repeat=4)
        )
        / 2
    )
    assert abs(distance - 1 / 5) < 1e-12


def test_collider_screen_digests():
    got = block.survey()
    assert got == json.loads(
        Path(__file__).with_name("block.json").read_text(encoding="utf-8")
    )
    g = 1 / sqrt(5)
    extra = got["masked"]
    row = extra["totals"]
    n = sum(map(sum, row["histogram"]))
    r = sqrt(log(160) / (2 * n))
    assert n == 5120 and row["parity"] == -n
    assert abs(row["products"] / (4 * n) - g) <= r
    assert abs(row["correct"] / n - 0.5) <= r and abs(extra["later"] / n - 0.5) <= r
    for bins in row["histogram"]:
        assert all((m > 0) == (i.bit_count() % 2 == 1) for i, m in enumerate(bins))
    for name in ("shared", "private"):
        c = (1 + 5 * g) / 6
        expected = (
            ((1 + g * g) / 2, (1 + g * g * c * c) / 2)
            if name == "shared"
            else (0.5, 0.5)
        )
        for actual, forecast in zip(got[name]["cross"], expected, strict=True):
            assert abs(actual / 2048 - forecast) <= sqrt(log(160) / 4096)
    for row, c in [
        (got["ordinary"]["totals"], (1 + 5 * g) / 6),
        (got["ordinary"]["oblique"], g),
        (got["request"]["totals"], 1 / 3),
        (got["calibrated"]["totals"], g),
    ]:
        n = sum(map(sum, row["histogram"]))
        r = sqrt(log(480) / (2 * n))
        assert abs(row["products"] / (4 * n) - c) <= r
        assert abs(row["correct"] / n - (1 + c * c) / 2) <= r
        assert abs(row["parity"] / n - c**4) <= 2 * r
        assert row["correct"] / n - r > 0.5
    literal = got["request"]["totals"]
    calibrated = got["calibrated"]["totals"]
    assert (calibrated["products"] - literal["products"]) / (4 * 5120) > 2 * sqrt(
        log(480) / 10240
    )


def test_correlated_preparation():
    for i in range(24):
        seed = 14236000 + i
        start = block.prepare(seed, "masked", (1, 1, -1, -1))
        for j in range(0, 20, 4):
            probes = [offers[0][1] for _, offers in start[j : j + 4]]
            signs = [network.side(0, k) * network.side(1, k) for k in probes]
            assert prod(signs) == -1
            assert signs == [block.masks(seed, h) for h in range(j, j + 4)]
