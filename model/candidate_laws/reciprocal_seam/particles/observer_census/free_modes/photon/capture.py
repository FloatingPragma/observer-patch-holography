"""Joint detector sign and radiative vacuum on the charged circuit."""

from math import exp, sqrt, sinh, factorial, asin, acos, cos
import json
import numpy as np
from scipy.linalg import expm
from scipy.stats import beta as binomial
from direction import launch_and_read, winding, N, SEED, need


def capture_lower(p, s, t):
    # Bound the vacuum-return amplitude on the odd tail by Cauchy-Schwarz.
    a = exp(-s) * t
    b = exp(-s) * (sinh(t) - t)
    need(0 <= p < a + b, "Success outside model")
    if p <= b:
        return 0.0
    return cos(asin(sqrt(b / (a + b))) + acos(sqrt(p / (a + b)))) ** 2


def fock(s, g, m, n):
    # First oscillator in the receiver direction, second in its orthogonal complement.
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    plus = expm(sqrt(s) * (a.T - a))
    minus = plus.T
    unit = g / sqrt(s)
    other = sqrt(m - abs(unit) ** 2)

    def arm(sign):
        def amplitudes(x):
            return np.array([(sign * x) ** j / sqrt(factorial(j)) for j in range(n)])

        return np.outer(amplitudes(unit), amplitudes(other)) * exp(-m / 2)

    forward, reverse = arm(1), arm(-1)
    vacuum = np.zeros_like(forward)
    vacuum[0, 0] = 1
    single = np.zeros_like(forward)
    single[1, 0], single[0, 1] = unit / sqrt(m), other / sqrt(m)
    orthogonal = np.zeros_like(forward)
    orthogonal[0, 1] = 1
    other_packet = np.zeros_like(forward)
    other_packet[1, 0], other_packet[0, 1] = -other / sqrt(m), unit.conjugate() / sqrt(
        m
    )
    odd = (forward - reverse) / sqrt(2 * (1 - exp(-2 * m)))
    even = (forward + reverse) / sqrt(2 * (1 + exp(-2 * m)))

    def prob(state, kind="coherent"):
        # Projection on vacuum in BOTH oscillators and the antisymmetric port.
        u = (plus @ state)[0, 0]
        v = (minus @ state)[0, 0]
        if kind == "marked":
            return (abs(u) ** 2 + abs(v) ** 2) / 4
        if kind == "same":
            v = u
        return abs(u - v) ** 2 / 4

    return dict(
        selected=prob(odd),
        blank=prob(vacuum),
        bright=prob(even),
        one_reference=prob(single),
        orthogonal=prob(orthogonal),
        perpendicular_to_source=prob(other_packet),
        marked_source=(prob(forward) + prob(reverse)) / 2,
        marked_detector=prob(odd, "marked"),
        same_route=prob(odd, "same"),
        marked_detector_blank=prob(vacuum, "marked"),
    )


def main():
    setup, _, z, unit, word = launch_and_read()
    first = sum(winding(word, i) for i in range(3))
    second = winding(word, 4)
    need(first == -second != 0, "Opposed windings")
    beta = first * unit
    m, s = np.vdot(z, z).real, np.vdot(beta, beta).real
    g = np.vdot(beta, z)
    t = abs(g) ** 2 / m
    analytic = exp(-s) * abs(np.sinh(g)) ** 2 / sinh(m)
    p = fock(s, g, m, 40)
    earlier = fock(s, g, m, 24)
    need(max(abs(p[k] - earlier[k]) for k in p) < 1e-12, "Fock convergence")
    need(
        abs(p["selected"] - analytic) < 1e-12
        and abs(p["one_reference"] - exp(-s) * t) < 1e-12,
        "Analytic independent prediction",
    )
    need(
        abs(p["marked_detector"] * 2 - analytic) < 1e-12
        and abs(p["marked_source"] - analytic * (1 - exp(-2 * m)) / 2) < 1e-12,
        "Route marks",
    )
    need(p["orthogonal"] < 1e-25 and p["blank"] < 1e-25 and p["bright"] < 1e-25, "Null")
    rng = np.random.default_rng(SEED + 1)
    records = {}
    error = 0.01 / (2 * len(p))
    for k, rate in p.items():
        n = int(rng.binomial(N, rate))
        lo = binomial.ppf(error, n, N - n + 1) if n else 0.0
        hi = binomial.ppf(1 - error, n + 1, N - n)
        need(lo <= rate <= hi, "Sampling")
        records[k] = dict(joint=n, interval=[lo, hi], predicted=float(rate))
    lo = records["selected"]["interval"][0]
    need(
        lo
        > max(
            records[k]["interval"][1]
            for k in ["marked_source", "marked_detector", "blank", "orthogonal"]
        ),
        "Sensitivity",
    )
    need(
        records["marked_detector_blank"]["interval"][0] > lo,
        "False clicks when dephased",
    )
    result = dict(
        **setup,
        seed=SEED + 1,
        per_setting=N,
        probe_norm=s,
        overlap=[g.real, g.imag],
        packet_projection=t,
        counts=records,
        one_lower_packet=capture_lower(lo, s, t),
        one_lower_unrestricted=capture_lower(lo, s, s)
    )
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
