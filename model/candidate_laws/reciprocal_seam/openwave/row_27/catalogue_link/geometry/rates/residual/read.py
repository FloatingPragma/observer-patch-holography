"""Recover two transfer coefficients from terminal covariance harmonics."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from mpmath import iv
from ..contact.port import read as port
from ..interval import read as hands

r = port.clock
HERE = Path(__file__).resolve().parent
real = r.a


def harmonic(means):
    """Coefficient of exp(+i theta), in quarter-turn order."""
    a, b, c, d = means
    return ((a - c) - 1j * (b - d)) / 4


def decode(first, second):
    # Rows contain harmonic of the first slot (or final bit), of its
    # product with the middle slot, and the phase-independent middle mean.
    b, left, u = first
    d, m, v = second
    alpha = m / d - left / b
    t2 = (alpha + u - v) / (3**0.5 / 2)
    return t2, t2 - alpha


def paths(full=False):
    source = r.run(full)
    assert source == json.loads((r.HERE / "readings.json").read_bytes())
    p, C, A = r.pump.chart()
    unit = [int(i == 7) for i in range(C.rows)]
    rows = list(r.rates.late.trace(p, unit, 4))
    launch = C[:, 8]
    plus = list(r.rates.late.trace(p, list(map(int, launch)), 2))
    assert [w[7] / 54 for w in plus] == [0, r.P]
    K = C * A.inv() * C.T
    assert Q(K[7, 7]) * 6 / 54**2 == r.COMM
    assert all(y == 0 for v in rows[:2] for j, y in enumerate(v) if p["right"][j] < 0)
    for n in (1, 2, 3):
        # A displaced earlier charge contributes the difference of adjacent
        # transfer coefficients. The field bracket gives the same answer.
        from_flux = K[:, 7] / 9
        if n > 1:
            last = from_flux * 0
            for _ in range(n - 1):
                from_flux, last = 2 * from_flux - K * from_flux / 9 - last, from_flux
        assert port.slots(p, list(map(Q, from_flux))) == port.slots(
            p, [x - y for x, y in zip(rows[n - 1], rows[n], strict=True)]
        )
    return source, [port.slots(p, x) for x in rows]


def clock_offsets(full):
    # Read the fields on copies where both clock cuts split at two, with
    # no read of the seven order bits. Each branch translates the two slots.
    _, p, C, _, cuts = hands.charts(full)
    terms = []
    for taps, d in cuts:
        for k in taps:
            v = [Q(x) if i == k else Q(0) for i, x in enumerate(d)]
            y = hands.pump.step(p, v, [Q(0)] * C.cols)[0]
            terms.append(port.slots(p, y))
    assert len(terms) == 7
    result = [sum(t[j] * t[j + 1] / 4 for t in terms) for j in (0, 3)]
    assert result == [Q(509, 24624), -Q(1, 1368)]
    return terms, result


def run(full=False):
    data, ts = paths(full)
    _, offsets = clock_offsets(full)
    assert ts[1] == (Q(1, 171), 0, -Q(1, 171)) * 2
    assert ts[2][1::3] == (Q(1, 2052), Q(1, 3078))
    assert ts[3][1::3] == (Q(3979, 2105352), Q(83, 77976))
    src = [(Q(m, 3) + n, -2 * Q(m), w) for m, n, w in r.pump.MIX]
    F = r.characteristic(src, 0, 1)
    V = iv.exp(-iv.mpf([3, 11]) / 5832)
    # Compare both signs of one exterior turn with the paired blank.
    amplitude = (1 - F) * V * abs(iv.sin(real(r.P))) / 16
    projected = amplitude * iv.sqrt(3) / 2
    stations = []
    for k, owner in zip((1, 4), r.OBSERVERS, strict=True):
        t2, t3 = ts[2][k], ts[3][k]
        assert ts[1][k] == 0 and t3 > t2 > 0
        stations.append(
            dict(
                owner=port.BASE + owner,
                hand_covariance=str(offsets[k // 3]),
                T2=str(t2),
                T3=str(t3),
                raw_ratio=str(t2 - t3),
                centered_ratio=r.bounds(real(t2) * iv.sqrt(3) / 2),
                signed_covariance=r.bounds(real(t2) * projected),
                exterior_only=r.bounds(real(t2) * projected / 171),
                exterior_single_sign=r.bounds(
                    real(t2) * V * F * iv.sqrt(3) / (32 * 171)
                ),
            )
        )
    assert 2 * ts[2][1] == 3 * ts[2][4]
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        contact_phase=str(r.COMM),
        pilot_phase=str(r.P),
        transfers=[list(map(str, v)) for v in ts],
        first_gate=["0", "pi"],
        other_gates="pi/6",
        phases=["0", "pi/2", "pi", "3pi/2"],
        on_bit_harmonic=r.bounds(V * F / 16),
        signed_bit_contrast=r.bounds(amplitude),
        stations=stations,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    opts = parser.parse_args()
    result = run(opts.full)
    if opts.verify:
        assert result == json.loads((HERE / "readings.json").read_bytes())
        print("Verified terminal corrections and both covariance forecasts.")
    else:
        print(json.dumps(result, indent=2))
