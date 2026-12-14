"""One local question on each independent four-visit trial.

Use the N or P guide and the two comparison classes of finite_threshold.md.
Randomize before the launch. Keep the guide unprobed up to the chosen visit.
Ask for just one integer electric cut c or one active odd sign including
its write, then keep a single bit. No controlled variation of time is needed.

Of 61 equiprobable tickets, 28 sample uniformly from the 36 pre-visit cuts.
Return yes with probability c²/36. The other 33 sample uniformly from the
nine active contacts and return the odd answer. With p the yes probability,

    (183/7) p = sum E[c²]/108 + (11/7) sum Pr(odd).

This is the four-visit response D with a positive bias of at most .0057.
It omits the same parked contribution as the certificate. Given its bounds,
classify at least 22,950 yes answers in 180,000 trials as a certain split,
fewer as the low pair. Error is below 1% for either promised input class.
No such inference applies to an arbitrary launch. The trial count is a
sufficient design for ideal independent repetitions, not an observed sample.

For threshold t=51/400 and a probability boundary p₀ on the relevant side,
the one-sided Bernoulli Chernoff bound is exp(−n KL(t || p₀)). More extreme
probabilities only improve it. As a function of t the divergence vanishes
with zero derivative at p₀ and has second derivative 1/(t(1−t)). Thus it
is at least (t−p₀)²/(2m(1−m)) for m=max(t,p₀) below 1/2.
"""

from fractions import Fraction as R
from hashlib import sha256
import json
from math import factorial, pi
from pathlib import Path

HERE = Path(__file__).parent
DATA = json.loads((HERE / "finite_threshold.json").read_bytes())
GAIN = R(183, 7)
THRESHOLD = R(51, 400)
BIAS = R(57, 10000)
TRIALS = 180000


def sample(rng, offset, electric, odd):
    """Each callback prepares one fresh trial and reads (visit, link)."""
    if rng.randrange(61) < 28:
        t, k = divmod(rng.randrange(36), 9)
        c = electric(t, k)
        assert -6 <= c <= 6
        return rng.randrange(36) < c * c
    layers = DATA["layers"]
    actions = [(t, k) for t in range(4) for k in layers[(offset + t) % 4]]
    return odd(*rng.choice(actions))


def test_single_read_dispatch():
    class Draw:
        def __init__(self, *picks):
            self.picks = iter(picks)

        def randrange(self, n):
            k = next(self.picks)
            assert 0 <= k < n
            return k

        def choice(self, options):
            return options[self.randrange(len(options))]

    def forbidden(*_):
        raise AssertionError("a second detector was called")

    for ticket in range(36):

        def electric(t, k):
            assert 9 * t + k == ticket
            return (ticket % 13) - 6

        yes = sum(
            sample(Draw(27, ticket, i), 0, electric, forbidden) for i in range(36)
        )
        assert yes == ((ticket % 13) - 6) ** 2
    for j in range(4):
        contacts = [
            sample(Draw(28, i), j, forbidden, lambda t, k: (t, k)) for i in range(9)
        ]
        assert sorted(k for t, k in contacts) == list(range(9))
        assert all(k in DATA["layers"][(j + t) % 4] for t, k in contacts)


def test_one_bit_and_sampling_bound():
    assert GAIN * R(28, 61 * 36 * 36) == R(1, 108)
    assert GAIN * R(33, 61 * 9) == R(11, 7)
    assert sorted(sum(DATA["layers"], [])) == list(range(9))
    assert 3.141592 < pi < 22 / 7
    assert 9 * (R(11, 7) - R(3141592, 2000000)) < BIAS
    assert TRIALS * THRESHOLD == 22950
    for side in ("N", "P"):
        row = DATA[side]
        low = R(row["low_ceiling"], DATA["unit"])
        floor = R(row["shift_64"], 64) - R(1, 200) - R(1, 10000)
        a, b = (low + BIAS) / GAIN, floor / GAIN
        assert a < THRESHOLD < b < R(1, 2)
        for p in (a, b):
            m = max(p, THRESHOLD)
            assert TRIALS * (p - THRESHOLD) ** 2 > 5 * 2 * m * (1 - m)
    assert sum(R(5**k, factorial(k)) for k in range(7)) > 100


def test_local_tickets_against_receipts():
    # The electric row is the mean sum of the nine squares divided by 108.
    # A uniformly selected electric ticket therefore succeeds with 1/3
    # of this row's value, before averaging the four visits.
    source = {}
    for name in ("split_mark", "paid_gap"):
        raw = (HERE / f"{name}.json").read_bytes()
        assert sha256(raw).hexdigest() == DATA["sources"][name]
        source[name] = json.loads(raw)
    unit = DATA["unit"]
    assert unit == source["split_mark"]["unit"]
    for side in ("N", "P"):
        for j, row in enumerate(DATA[side]["comparisons"]):
            visits = source["split_mark"][side][j]
            trials = [
                [[line[i] for line in visit] for visit in visits] for i in range(4)
            ]
            split = source["paid_gap"][side][j]["visits"][:4]
            trials.append(
                [[round(unit * line[2]) for line in visit] for visit in split]
            )
            prices = [*row["low_probes"], row["heralded"]]
            for readings, d in zip(trials, prices, strict=True):
                field = R(sum(v[0] for v in readings), 12 * unit)
                contact = R(sum(sum(v[1:]) for v in readings), 9 * unit)
                p = (28 * field + 33 * contact) / 61
                assert 0 <= GAIN * p - R(d, unit) < BIAS
                assert (p >= THRESHOLD) == (d == row["heralded"])
