"""A two-contact covariance comparison after any paired wait."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix

from .. import read as held
from ....joint import read as joint

HERE = Path(__file__).resolve().parent
TAPS = (10, 23)
W = Q(25, 1224)


def restricted(u, contacts):
    return Matrix(
        [u[tuple(sorted((a, b)))] * (1 if a < b else -1) for a, b in contacts]
    )


def pack(matrix):
    return [[str(v) for v in line] for line in matrix.tolist()]


def slope(g, shift):
    return (g * shift.T + shift * g.T) / W


def bounds(patch, offset):
    M0, M1, _ = joint.moments(patch)
    assert Q(M0[2, 2]) == Q(3, 17)
    assert Q(M0[1, 1]) == Q(35, 204) < Q(3, 17)
    assert M1[1, 1] == M1[2, 2]
    assert 9 * 12 * M0[2, 2] * M1[2, 2] < Q(9, 2) ** 2
    assert 12 * M1[1, 1] ** 2 > Q(18, 5) ** 2
    assert 12 * (M1[1, 1] + M1[2, 2] - 2 * M1[1, 2]) ** 2 > Q(38, 5) ** 2
    # Every small face column has all its neighbours among the four listed ones.
    assert all(
        0 <= a < 4 and 0 <= b < 4
        for a, b in zip(patch["left"], patch["right"], strict=True)
        if a in (0, 1, 3) or b in (0, 1, 3)
    )
    # Bound the second contact in each of the three classes of classical centres.
    m = Q(3, 17)
    assert abs(offset) == Q(15, 34)
    x, y, z = Q(23, 20), Q(12, 5), Q(19, 4)
    assert (
        y > x + abs(offset)
        and Q(4, 3) * 9 * Q(59, 204) * m < (y - x - abs(offset)) ** 2
    )
    assert z > x and Q(4, 3) * 54 * m < (z - x) ** 2
    high = Q(9, 2) + (548 * x * x + 204 * y * y + 64 * z * z) / 816
    assert high < Q(43, 5)
    limit = (303 * high - 324 * Q(18, 5) - 216 * Q(38, 5)) / 85
    assert limit < -2
    e = Q(4, 10**8)
    assert 2 * (4 * high * e + 2 * e**2) < Q(398, 10**8) < 4 * W / (20 * 1024)
    return dict(
        blank_second_below="9/2",
        first_above="18/5",
        difference_above="38/5",
        second_below=str(high),
        determinant_slope_over_work_below=str(limit),
    )


def writer(patch):
    p, word, _, _ = joint.channel.launch()
    assert p == patch
    step = held.r.price.send.step
    delta = step(patch, word)
    assert [delta[j] for j in TAPS] == [Q(1, 171), Q(-1, 171)]
    source = [3 * int(i == 6) for i in range(len(word))]
    one = step(patch, source)
    assert all(
        min(i, j) >= 0
        for i, j, x in zip(patch["left"], patch["right"], one, strict=True)
        if x
    )
    two = [x + y - z for x, y, z in zip(one, step(patch, one), source, strict=True)]

    def price(before, after):
        return (
            sum(u * (u + v + w) for u, v, w in zip(word, before, after, strict=True))
            / 36
        )

    assert price(source, one) == Q(1, 6)
    assert price(one, two) == Q(3077, 18468)
    return dict(
        gain=[str(delta[j]) for j in TAPS],
        on_transfer_after_one="1/6",
        on_transfer_after_two="3077/18468",
    )


def run(full=False):
    raw = (held.HERE / "readings.json").read_bytes()
    result = held.run(full)
    assert result == json.loads(raw)
    p, edges = joint.setup()
    contacts = [tuple(p["taps"][j][:4:3]) for j in TAPS]
    assert contacts == [(1360241594, 1360241595), (1360241243, 1360241240)]
    assert all(t in edges for t in contacts)
    g, d = [restricted(u, contacts) for u in held.gradients()]
    _, volts = held.r.patch()
    v = [Matrix([volts(cols)[t] for t in contacts]) for cols in held.r.MATCHED]
    assert v[-1] - v[0] == g and v[-1] + v[0] == 2 * v[1]
    assert all(max(abs(u[0]), abs(u[1])) < Q(23, 20) for u in v)
    assert abs(d[0]) < abs(d[1])
    parked = slope(g, Matrix([Q(-1, 6)] * 2))
    retained = slope(g, 3 * d / 2)
    assert parked * 5 == Matrix([[4, -10], [-10, -24]])
    assert retained * 85 == Matrix([[87, -216], [-216, -540]])
    assert retained.det() == -Q(93636, 7225)
    return dict(
        release=result["release"],
        run=result["run"],
        manifest_sha256=result["manifest_sha256"],
        retained_sha256=sha256(raw).hexdigest(),
        contacts=list(map(list, contacts)),
        work=str(W),
        voltage_change=list(map(str, g)),
        service_minus_reference=list(map(str, 3 * d / 2)),
        parked_one_over_work=pack(parked),
        retained_any_over_work=pack(retained),
        all_waits=bounds(p, 3 * d[1]),
        writer=writer(p),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    result = run(args.full)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print("Verified the retained two-contact determinant and final writer.")
    else:
        print(json.dumps(result, indent=2))
