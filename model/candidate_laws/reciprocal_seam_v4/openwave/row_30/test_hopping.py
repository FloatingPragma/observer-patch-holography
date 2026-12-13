"""Separate the five measured angles from any scalar first-harmonic band."""

from itertools import product
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext


def test_nearest_neighbour():
    iv = MPIntervalContext()
    iv.dps = 36
    data = json.loads(
        Path(__file__).with_name("waves.json").read_bytes(), parse_float=str
    )
    assert data["probability_sensitivity"] == "1e-09"
    noise = iv.mpf("1e-9") * iv.mpf([-1, 1])

    def raw(x):
        return iv.mpf(x) + noise

    def read(r, n):
        sine, cosine = (5 * raw(x) - 1 for x in r["fringes"][::-1])
        assert cosine > 0 and iv.cos(iv.mpf(r["pitch"])) in cosine
        k = iv.atan2(sine, iv.sqrt(1 - sine**2))
        assert iv.mpf(r["pitch"]) in k
        u = (3 - 5 * sum(map(raw, r["returns"][n - 1]))) / 2
        return k, iv.atan2(iv.sqrt(u), iv.sqrt(1 - u)) / n

    def cardinal(x, i, j, other):
        def factor(t):
            return iv.sin((x - t) / 2) / iv.sin((i - t) / 2)

        return factor(j) * factor(other)

    speed2 = raw(data["neutral"]["transfer"])
    assert [d["f"] for d in data["charged"]] == [-1, 0]
    for d, floor, ceiling in zip(
        data["charged"], (".002896", ".000446"), (".000013", ".0000021"), strict=True
    ):
        records = {r["pitch"]: r for r in d["records"]}
        for n in (1, 2):
            k, w = zip(
                *(read(records[t], n) for t in ("-0.1", "0.0", "0.1", "-0.05", "0.05")),
                strict=True,
            )
            for x, y in zip(k, w, strict=True):
                assert abs(y - iv.sqrt(w[1] ** 2 + speed2 * x**2)) < iv.mpf(ceiling)

            nodes = k[:3]
            rows = [
                [cardinal(x, *(nodes[i:] + nodes[:i])) for i in range(3)] for x in k[3:]
            ]
            avg = [(a + b) / 2 for a, b in zip(*rows, strict=True)]
            assert all(a > 0 for a in avg) and 1 in sum(avg)
            gap = sum(w[3:]) / 2 - sum(a * b for a, b in zip(avg, w[:3], strict=True))
            assert gap > 2 * iv.mpf(floor)

            # Also allow the signed band to change sign under the absolute value.
            # Choose a positive sign at zero using the overall sign symmetry.
            for signs in product((1, -1), repeat=5):
                if signs[1] < 0 or min(signs) == 1:
                    continue
                z = [a * b for a, b in zip(signs, w, strict=True)]
                assert any(
                    abs(y - sum(a * b for a, b in zip(row, z[:3], strict=True)))
                    > iv.mpf(".01") * (1 + sum(map(abs, row)))
                    for row, y in zip(rows, z[3:], strict=True)
                )
