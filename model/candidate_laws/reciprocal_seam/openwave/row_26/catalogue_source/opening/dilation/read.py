"""Recover phase work and its uniform area derivative from integer waits."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb, lcm
from pathlib import Path
import subprocess
from sympy import Matrix, Poly, Symbol
from .. import phase

HERE = Path(__file__).resolve().parent
send = phase.p.send
m = send.m


def moments(patch, src):
    """Stop before the first input to K that could touch an unknown face."""
    v = [int(i == src) for i in range(len(patch["taps"]))]
    mu, arms = [Q(1)], []
    for _ in range(len(patch["ids"])):
        if any(
            x and min(i, j) < 0
            for x, i, j in zip(v, patch["left"], patch["right"], strict=True)
        ):
            return mu, arms
        den = lcm(*(x.denominator for x in v))
        arms.append([int(x * den) for x in v])
        assert max(map(abs, arms[-1])) < 2**53
        w = [(x - y) / 4 for x, y in zip(v, send.step(patch, v), strict=True)]
        mu.extend(
            [sum(x * y for x, y in zip(v, w, strict=True)), sum(y * y for y in w)]
        )
        v = w
    raise ValueError("The aperture did not encounter an open boundary")


def coefficient(n, j):
    # Expand U_{n-1}(1-2x).
    return (-4) ** j * comb(n + j, 2 * j + 1)


def waits(mu, first):
    return [
        n * first - sum((coefficient(n, j) * mu[j] for j in range(1, n)), Q(0)) / 12
        for n in range(1, len(mu) + 1)
    ]


def invert(phases):
    """Return the moments of the unit seam. No use of the exterior graph."""
    mu = [Q(1)]
    for n, phi in enumerate(phases[1:], start=2):
        rhs = 12 * (n * phases[0] - phi)
        mu.append(
            (rhs - sum(coefficient(n, j) * mu[j] for j in range(1, n - 1)))
            / coefficient(n, n - 1)
        )
    return mu


def expectation(poly, mu):
    return sum(x * y for x, y in zip(poly, mu, strict=True))


def radau(mu, endpoint, derivative, degree=24):
    """Rational Hermite lower or upper polynomial with a uniform series tail."""
    d = (len(mu) - 1) // 2
    assert len(mu) == 2 * d + 1 and degree > 2 * d
    w = [y - endpoint * x for x, y in zip(mu[:-1], mu[1:], strict=True)]
    gram = Matrix(d, d, lambda i, j: w[int(i + j)])
    q = list(map(Q, -gram.inv() * Matrix(w[d:]))) + [Q(1)]
    nodes = Poly.from_list(q[::-1], Symbol("x"))
    assert nodes.eval(0) and nodes.eval(Q(1, 4)) and nodes.count_roots(0, Q(1, 4)) == d
    mod = [Q(0)] * (len(mu) + 1)
    for i, s in enumerate(q):
        for j, t in enumerate(q):
            mod[i + j] -= endpoint * s * t
            mod[i + j + 1] += s * t
    assert mod[-1] == 1
    # Horner evaluation mod (x-endpoint) q(x)^2, in ascending powers.
    rem = [Q(0)] * len(mu)
    for k in range(degree, 0, -1):
        a = Q(4**k, (2 * k + 1) * comb(2 * k, k))
        rem[0] += k * a if derivative else a
        rem = [
            x - rem[-1] * y for x, y in zip([Q(0)] + rem[:-1], mod[:-1], strict=True)
        ]
    if endpoint:
        rem[0] += (
            Q(3 * degree + 4, 9 * 4**degree) if derivative else Q(1, 3 * 4**degree)
        )
    return [x / 8 for x in rem]


def enclosure(mu, derivative):
    polys = [radau(mu, u, derivative) for u in (Q(0), Q(1, 4))]
    low, high = [expectation(poly, mu) for poly in polys]
    assert 0 < low < high
    # Freeze the polynomials before applying their linear functionals to noisy data.
    norm = max(
        sum(
            abs(
                expectation(
                    poly, [Q(0)] + invert([Q(i == j) for j in range(len(mu))])[1:]
                )
            )
            for i in range(len(mu))
        )
        for poly in polys
    )

    def outward(x, sign):
        return str(Q(sign * ((sign * x * 10**13) // 1), 10**13))

    return dict(
        bounds=[outward(low, 1), outward(high, -1)],
        phase_error_multiplier=outward(norm, -1),
    )


def run(full=False):
    data = phase.data()
    assert m.matches(phase.HERE / "phases.json", data)
    _, patches, _ = m.source_data()
    source = json.loads((phase.HERE / "readings.json").read_bytes())
    inputs, rows = [], []
    for case, record in zip(source["cases"], data["cases"], strict=True):
        patch = next(u for u in patches if u["ids"][:2] == case["faces"])
        assert patch["complete"]
        src = next(
            i for i, t in enumerate(patch["taps"]) if [t[0], t[3]] == case["partners"]
        )
        mu, arms = moments(patch, src)
        inputs.append(dict(**patch, arms=arms))
        reduced = waits(mu, Q(0))
        for trial in record["trials"]:
            for values in trial["by_gain_endpoint"]:
                seq = waits(mu, Q(values[0]))
                assert list(map(str, seq[:3])) == values
                assert max(map(abs, seq)) < 1 and invert(seq) == mu
        recovered = invert(reduced)
        rows.append(
            dict(
                faces=case["faces"],
                partners=case["partners"],
                phase_minus_linear=list(map(str, reduced)),
                seam_moments=list(map(str, recovered)),
                clock_minus_quadratic=enclosure(recovered, False),
                minus_area_derivative=enclosure(recovered, True),
            )
        )
    old = json.loads((m.HERE / "readings.json").read_bytes())
    digest = old["hashes"]["engine_sha256"]
    if full:
        engine = m.LDC / "sphere-field.js"
        assert (
            sha256((m.ARCHIVE / m.RUN / "manifest.json").read_bytes()).hexdigest()
            == m.PIN
        )
        assert sha256(engine.read_bytes()).hexdigest() == digest
        replies = json.loads(
            subprocess.check_output(
                ["node", str(send.HERE / "field.mjs"), str(engine)],
                input=json.dumps(inputs),
                text=True,
            )
        )
        for patch, vals in zip(inputs, replies, strict=True):
            for v, answer in zip(patch["arms"], vals, strict=True):
                assert send.step(patch, v) == list(map(Q, answer))
    return dict(
        release=m.RELEASE,
        run=m.RUN,
        manifest_sha256=m.PIN,
        engine_sha256=digest,
        phase_sha256=sha256((phase.HERE / "phases.json").read_bytes()).hexdigest(),
        cases=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the exact checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.full)
    if args.verify:
        assert m.matches(HERE / "readings.json", result)
        print("Verified catalogue phases, generator work and area response.")
    else:
        print(json.dumps(result, indent=2))
