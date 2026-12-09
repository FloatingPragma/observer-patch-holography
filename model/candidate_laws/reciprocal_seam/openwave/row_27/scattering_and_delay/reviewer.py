"""Reconstruct the rational optics from local impulse records, without the matrix transfer routine."""

import cmath
import json
from math import acos, pi

import sympy as sp

from . import experiment as lab


def reconstruct(sequences):
    train = 20
    degree = 9
    left, right = [], []
    for values in sequences.values():
        for n in range(degree, train):
            left.append([values[n - k] for k in range(1, degree + 1)])
            right.append(-values[n])
    A, v = sp.Matrix(left), sp.Matrix(right)
    assert A.rank() == degree
    q = [1, *A.gauss_jordan_solve(v)[0]]
    numerators = {}
    for which, values in sequences.items():
        convolved = [
            sum(q[k] * values[n - k] for k in range(min(n, degree) + 1))
            for n in range(len(values))
        ]
        assert not any(convolved[degree:]), (
            "Held impulse record misses the measured recurrence"
        )
        numerators[which] = convolved[:degree]
    return numerators


def review():
    receipt = json.loads((lab.HERE / "result.json").read_bytes())
    chart, nodes, edges, words, *_ = lab.ports.original.meter.chamber(None)
    stored = json.loads((lab.ports.HERE / "three_incident_faces.json").read_bytes())
    masks, _, base = lab.ports.bench(stored, chart)
    faces = chart["faces"] + [masks[0]]
    raw = next(lab.echo.word_inputs(base, nodes, edges, words))

    def acquire(events):
        return lab.trace(raw, faces, events, length=32)

    blank = acquire({})
    series = {}
    for name, act in (("tag", lab.TAG), ("charge", lab.CONTACT), ("side", lab.PILOT)):
        # Unit step in material-written electric flux. Physical amplitudes are already included.
        for i, values in enumerate(
            zip(*lab.difference(acquire({0: [act]}), blank), strict=True)
        ):
            series[name, i] = values
    numerators = reconstruct(series)
    damaged = series.copy()
    damaged["tag", 0] = (*damaged["tag", 0][:-1], damaged["tag", 0][-1] + 1)
    try:
        reconstruct(damaged)
    except AssertionError as err:
        assert "Held impulse" in str(err)
    else:
        raise ValueError("Corrupt held receiver mark passed")
    for point, omega in [("-I", pi / 2), ("3/5 - 4*I/5", acos(0.6))]:

        def response(a, tap, w):
            z = cmath.exp(-1j * w)

            def word(name):
                return sum(float(c) * z**n for n, c in enumerate(numerators[name, tap]))

            return (1 - z) * word("tag") + a * z**3 * word("charge")

        def derivative(a, tap):
            width = 1e-6
            return -cmath.phase(
                response(a, tap, omega + width) / response(a, tap, omega - width)
            ) / (2 * width)

        for group in receipt["spectra"].values():
            high, low = [
                sum(bound) / 2 for bound in group["native_marked_contact_amplitudes"]
            ]
            lo, hi = group["source_difference_group_delay_samples"][point]
            for tap in (0, 1):
                measured = derivative(high, tap) - derivative(low, tap)
                assert lo - 3e-8 <= measured <= hi + 3e-8
            z = cmath.exp(-1j * omega)
            ratio = response(high, 1, omega) / response(high, 0, omega)
            assert abs(ratio + 1 / (18 * z.real - 12)) < 1e-9
    print(
        "Local impulse records recover nine recurrence coefficients; twelve withheld samples per input validate both group-delay contrasts and reject a one-unit corruption."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the scientific review")
    review()
