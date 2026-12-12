"""One free winding, recorded at two Level 202 stations after stock restoration."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import sys

from ...central_capacity import measure as source

HERE = Path(__file__).resolve().parent
PIN = "532668ad0f4f470739c2c1f88b947037bb4d4b67a08c64a90ab2c4db2122dc09"
LAST = 128


def remote(z):
    """Back out the opposite increment at n−2 using only the first n home increments."""
    a = [*z, -z[1]]  # index −1 by odd extension of the zero opening face field
    return [Q(0), Q(0), Q(0)] + [
        81 * (a[n] + a[n - 4]) - 216 * (a[n - 1] + a[n - 3]) + 305 * a[n - 2]
        for n in range(3, len(z))
    ]


def crests(a):
    return [
        j
        for j in range(1, len(a) - 1)
        if a[j] > Q(1, 100) and a[j - 1] < a[j] > a[j + 1]
    ]


def window(z, w):
    received = remote(z)
    assert received[2:] == w[:-2]
    s = crests(z)
    b = crests(received)
    assert len(s) == len(b)
    count = len(s)
    assert all(x < y for x, y in zip(s[:count], b[:count], strict=True))
    return dict(
        home=s,
        returned=b,
        delays=[b[i] - s[i] for i in range(count)],
        home_grid=[round(v * 10**9) for v in z],
        beacon_grid=[round(v * 10**9) for v in w],
    )


def run():
    raw = source.RAW.read_bytes()
    assert sha256(raw).hexdigest() == PIN
    sample = json.loads(raw)
    graph, seams, rings, rim, c, k, blocked = source.survey(sample)
    assert blocked == 14
    stocks, base = source.calibration(graph, seams, rings, rim, c, k)

    def trace(word):
        field = source.write(graph, seams, rings, base, stocks, word)
        a, b = source.local_trace(field, LAST)
        return [Q(0), *a], [Q(0), *(-v for v in b)]

    parked = trace((0, 0))
    assert all(not any(row) for row in parked)
    z, w = trace((0, 1))
    opposite = trace((0, -1))
    assert all(
        [-v for v in row] == rev for row, rev in zip((z, w), opposite, strict=True)
    )
    pair = trace((1, 1))
    assert pair[0] == pair[1]
    assert all(p == q + r for p, q, r in zip(pair[0], z, w, strict=True))
    first = window(z, w)
    together = window(*pair)
    assert set(together["delays"]) == {2}
    indices = [2, 7, 10, 14]
    assert [first["delays"][i] for i in indices] == [7, 4, 7, 4]
    for data in [first, together]:
        a = [Q(j, 10**9) for j in data["home_grid"]]
        assert crests(a) == data["home"] and crests(remote(a)) == data["returned"]
        for y in [a, remote(a)[3:]]:
            assert min(abs(p - q) for p, q in zip(y, y[1:])) > Q(2, 10**6)
            assert min(abs(v - Q(1, 100)) for v in y) > Q(1, 10**6)
    return dict(
        release=sample["release"],
        manifests=sample["manifests_sha256"],
        port_survey=PIN,
        taps=source.TAPS,
        writers=source.HOMES,
        clock_indices=indices,
        one=first,
        two=together,
    )


if __name__ == "__main__":
    result = json.dumps(run(), indent=2) + "\n"
    if sys.argv[1:] == ["--write"]:
        (HERE / "record.json").write_text(result)
    else:
        assert result == (HERE / "record.json").read_text()
