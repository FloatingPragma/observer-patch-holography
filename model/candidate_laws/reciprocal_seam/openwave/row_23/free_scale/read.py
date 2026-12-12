"""Recover the terminal response from charge comparisons and crossing work."""

from cmath import exp as phase_factor, phase
from fractions import Fraction
from hashlib import sha256
import json
from math import exp, fsum, sin
from pathlib import Path

HERE = Path(__file__).parent
TOL = 1e-8


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def observe(d):
    """Recover the complex contrast. Direct work averages to zero."""

    def decode(prices):
        direct, echo, quarter = prices
        assert direct == 0
        return complex(12 * echo / d["unit"] - 1, 1 - 12 * quarter / d["unit"])

    return decode


def verify(d):
    assert (
        d["manifest_sha256"]
        == "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6"
    )
    assert (
        d["sphere"]
        == "bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593"
    )
    assert d["design"] == digest(HERE / "DESIGN.md")
    assert d["hardware_sha256"] == digest(HERE.parent / "two_cut/acquire.py")
    assert (d["owners"], d["writer"], d["reader"], d["visitor_seat"]) == (
        [481, 483],
        480,
        291,
        290,
    )
    assert d["links"][0] == [403, 2, 3, 400, 1, 0, 23]
    assert d["unit"] == 10**12 and d["frames"] == ["direct", "echo", "quarter_echo"]
    assert (d["wait"], d["guard"]) == (260, 2)
    assert d["ages"] == [[], *[[k] for k in range(256)], [0, 1], [0, 128]]
    assert d["rates"] == ["0", "1/128", "1/64", "1/36", "1/32", "1/24", "1/16"]
    assert [c["after"] for c in d["cases"]] == [None, 0, 32, 64, 128]
    assert [c[0] for c in d["calibration"]] == [0, 1, 13, 31, 61, 127]
    # Independent check of the work/contrast conversion on each basis input.
    for item, charge in zip(d["circuit"], [-3, 0, 0, 0, 0], strict=True):
        e = 1 + charge
        assert item["F"][0] == e and item["shifted"][0] == [e + 1, item["F"][1]]
        assert item["prices"][0] == ((e + 1) ** 2 - e**2) / 18


def average(samples, s):
    weights = [exp(-s * k) for k in range(len(samples))]
    return fsum(a * b for a, b in zip(samples, weights)) / fsum(weights)


def theory(r, s):
    return 1 if r is None else 1 - 2 * exp(-r * s) / (1 + exp(-128 * s))


def crossing(curve, r):
    if r is None:
        return None
    orientation = -1 if r == 0 else 1
    lo, hi = 0, 1 / 16
    assert orientation * curve(lo) < 0.5 < orientation * curve(hi)
    for _ in range(48):
        mid = (lo + hi) / 2
        if orientation * curve(mid) < 0.5:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def compare(d):
    verify(d)
    decode = observe(d)
    # Only the 0- and 1-record comparisons set the free phase per record.
    z = {n: decode(p) for n, p in d["calibration"]}
    omega = -phase(z[1] * z[0].conjugate())
    assert abs(omega - 1 / 36) < 2e-11
    clock = max(abs(v - phase_factor(-1j * omega * n)) for n, v in z.items())
    assert clock < TOL
    results = []
    reference = None
    for c in d["cases"]:
        r = c["after"]
        assert c["exchanges"] == ([] if r is None else [130 - r, 258 - r])
        # Infer the sign at each record from sharp charge copies, without
        # the visitor price or the exchange schedule.
        a, b = c["first_left"], c["first_centre"]
        assert len(a) == len(b) == d["wait"] and set(a + b) == {"0", "1"}
        sigma = [int(x) - int(y) for x, y in zip(a, b)]
        assert sigma == [
            (-1) ** sum(t >= e for e in c["exchanges"]) for t in range(d["wait"])
        ]
        observed = []
        marked = []
        expected = []
        assert set(c["records"]) == set(range(len(c["prices"])))
        for ix, ages in zip(c["records"], d["ages"], strict=True):
            prices, mark = c["prices"][ix]
            observed.append(decode(prices))
            marked.append(decode(mark))
            exposure = sum(sigma[d["wait"] - d["guard"] - 1 - k] for k in ages)
            expected.append(phase_factor(1j * omega * (2 * exposure - sum(sigma))))
        worst = max(abs(u - v) for u, v in zip(expected, observed))
        assert worst < TOL and max(map(abs, marked)) < 1e-10
        blank = observed[0]
        if r is not None:
            if reference is None:
                reference = blank
            assert abs(reference - blank) < 1e-10 and sum(sigma) == 4
        # Divide by the free calibration and a common empty comparison.
        delta = [z * blank.conjugate() for z in observed[1:]]
        single = [v.imag / sin(2 * omega) for v in delta[:-2]]
        predicted = list(reversed(sigma[2:-2]))
        single_error = max(abs(x - y) for x, y in zip(single, predicted, strict=True))
        assert single_error < TOL
        values = []
        for rate in d["rates"]:
            s = float(Fraction(rate))
            observed_h = average(single, s)
            assert abs(observed_h - average(predicted, s)) < TOL
            assert abs(observed_h - theory(r, s)) < TOL
            values.append(round(observed_h, 9))
        half = crossing(lambda s: average(single, s), r)
        predicted_half = crossing(lambda s: theory(r, s), r)
        if r is not None:
            assert abs(half - predicted_half) < 1e-9
        adjacent, separated = map(phase, delta[-2:])
        assert abs(adjacent - (1 if r != 0 else -1) * 4 * omega) < TOL
        assert abs(separated - (4 * omega if r is None else 0)) < TOL
        results.append(
            dict(
                after=r,
                unprobed=c["prices"][c["records"][0]][0],
                signed_wait=sum(sigma),
                distinct_single=len(set(c["records"][1:-2])),
                normalized_response=values,
                half_per_record=None if r is None else round(half, 10),
                phase_adjacent=round(adjacent, 9),
                phase_separated=round(separated, 9),
                max_contrast_error=round(worst, 12),
                max_response_error=round(single_error, 12),
            )
        )
    return dict(
        free_radians_per_record=round(omega, 10),
        max_clock_error=round(clock, 12),
        rates_per_record=d["rates"],
        price_unit=d["unit"],
        comparisons=results,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    path = HERE / "records.json"
    print(
        json.dumps(
            dict(records_sha256=digest(path), **compare(json.loads(path.read_bytes()))),
            indent=2,
        )
    )
