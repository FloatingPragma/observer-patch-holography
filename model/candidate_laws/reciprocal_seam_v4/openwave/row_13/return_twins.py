"""A separated imitation of two touching triples on a panel of nine delays."""

from itertools import product
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

from . import return_window as walk
from . import triple_packet as packet

OUT = Path(__file__).with_suffix(".json")
LAGS = 9
RADIUS = 56
CENTRES = 97
SCALE = 10**10
STARTS = {"CLC": (220, 222, 221), "CCL": (220, 221, 222)}


def homes():
    """First valid three centres for each available electric offset."""
    out = {}
    step = 2 * RADIUS + 2
    end = walk.HIGH - RADIUS + 1
    for x in range(47 + RADIUS, end - 2 * step):
        for y in range(x + step, end - step):
            for z in range(y + step, end):
                r = 5 * (x - 221) - 21 * (y - 221) + 9 * (z - 221)
                out.setdefault(r, (x, y, z))
    return out


def templates(slots):
    # The absolute ratios in the mode construction are independent of home.
    defect, tail, shift, variance = (arb(0) for _ in range(4))
    outside, far, wide = arb(0), arb(0), arb(0)
    for i, (slope, x) in enumerate(zip(packet.SLOPES, packet.MATCH, strict=True)):
        v, error = packet.mode(slope, RADIUS, x, slots)
        p = [abs(z) ** 2 for z in v]
        # Column overlaps from distinct one-rank phases. Absolute offsets
        # share the same profile even partway through the ideal sweep.
        for j in range(1, 104):
            assert abs(2 * (arb(7 * j * slope) / 216).sin()) > arb(".014")
        wide += sum(z for j, z in enumerate(p) if abs(j - RADIUS) > 7)
        far += sum(abs(z) for j, z in enumerate(v) if abs(j - RADIUS) > (8, 6, 8)[i])
        for row in range(69 + 128 * i, 130 + 128 * i):
            outside += sum(
                z
                for j, z in enumerate(p)
                if not 61 <= row - (j - RADIUS) - 114 * i <= 164
            )
        defect += error
        tail += sum(z for j, z in enumerate(p) if abs(j - RADIUS) > 15)
        first = sum((j - RADIUS) * z for j, z in enumerate(p))
        second = sum((j - RADIUS) ** 2 * z for j, z in enumerate(p))
        shift += slope * first
        variance += slope**2 * (second - first**2)
    assert abs(shift) < arb(".001") and defect < arb("5e-9")
    miss = (tail.sqrt() + ((packet.WRITES + 6) // 7) * defect) ** 2
    control_loss = (wide.sqrt() + ((packet.WRITES + 6) // 7) * defect) ** 2
    assert control_loss < arb(".003")
    assert miss < arb("7e-6")
    assert outside < arb(".002") and far < arb(".238")
    single = (1 + 103 * 2 * defect / arb(".014")).sqrt() + 7 * defect
    assert single**2 < arb("1.0001")
    # Lower square of the analysis map on the terminal position test.
    upper = arb("1.0001")
    invalid = (upper.sqrt() + far / 3) ** 3 - upper.sqrt() ** 3
    assert invalid < arb(".258")
    lower = 1 - (3 * 60 * (upper - 1) + outside) - invalid**2
    assert lower > arb(".909") and upper**3 < arb("1.00031")
    leak = 8 * upper * defect * ((packet.WRITES + 6) // 7)
    assert leak < arb(".006")
    assert ((1 - lower / upper**3).sqrt() + leak / (upper**3).sqrt()) ** 2 < arb(".10")
    return dict(
        frequencies_per_side=CENTRES,
        outside_trace_upper=int((outside * SCALE).ceil().unique_fmpz()),
        trim_tail_upper=int((far * SCALE).ceil().unique_fmpz()),
        control_failure_upper=int((control_loss * SCALE).ceil().unique_fmpz()),
        step_error_upper=int((defect * SCALE).ceil().unique_fmpz()),
        failure_upper=int((miss * SCALE).ceil().unique_fmpz()),
        variance_lower_rungs_squared=int(variance.floor().unique_fmpz()),
    )


def moments(slots, start):
    """Meet halfway. Each matching is symmetric, so use a bilinear pairing."""

    def forward(calendar, length):
        v = [{start: acb(1)}]
        for _ in range(length):
            v.append(walk.visit(v[-1], calendar))
        return v

    lhs = forward(6 - slots, LAGS // 2)
    rhs = forward(slots, (LAGS + 1) // 2)
    direct = [acb(1)]
    exchanged = [acb(0)]
    for n in range(1, LAGS + 1):
        left, right = lhs[n // 2], rhs[(n + 1) // 2]
        direct.append(sum(z * right.get(w, 0) for w, z in left.items()))
        exchanged.append(
            sum(z * right.get((b, a, k), 0) for (a, b, k), z in left.items())
        )
    return direct, exchanged


def gram(sign, direct, exchanged):
    a = [u + sign * v for u, v in zip(direct, exchanged, strict=True)]
    margin = arb(".305")
    # Positive leading minors of Gram minus margin times the identity.
    for n in range(1, LAGS + 2):
        g = acb_mat(n, n)
        for i, j in product(range(n), repeat=2):
            g[i, j] = a[j - i] if j >= i else a[i - j].conjugate()
            if i == j:
                g[i, j] -= margin
        assert g.det().real > 0

    def rounded(z):
        return int((z * SCALE + arb(1) / 2).floor().unique_fmpz())

    return [[rounded(z.real), rounded(z.imag)] for z in a[1:]]


def receipt():
    _, slots, manifest = packet.work_order.chart()
    places = homes()
    with ctx.workdps(150):
        spacing = arb(7) / 108
        assert (CENTRES - 1) * spacing < 2 * arb.pi() < CENTRES * spacing
        allowance = 2 * sum(
            (k * spacing) ** 2 / 8 + k * arb("5e-9") for k in range(1, LAGS + 1)
        )
        assert allowance < arb(".300")
        data = dict(manifest=manifest, scale=SCALE, packet=templates(slots))
        for name, start in STARTS.items():
            level = walk.launch.price(start)
            assert all(level - 5601 + j in places for j in range(-CENTRES, CENTRES + 1))
            a, b = moments(slots, start)
            data[name] = dict(level=level, even=gram(1, a, b), odd=gram(-1, a, b))
    return data


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
