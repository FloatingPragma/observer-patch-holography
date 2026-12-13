"""One negative and one positive charge report against two neutral end pairs."""

import argparse
import json
from math import asin, atan2, hypot, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from ...runner import check
from .apparatus import PATHS, at, book, wiring

TRIALS = 2**46
SEED = 202612031334
# Simultaneous 99% coverage for at most 128 signed or binary means.
ERROR = sqrt(2 * log(256 / 0.01) / TRIALS) + 1e-10
CHI = 1 / PHASE_DENOMINATOR


def prepare(s, path, k):
    """Supply the minimum of the two-position neutral comparison at each end."""
    d = CHI * (6 * k - 9) / 2
    x = (1 + d / hypot(RATE, d)) / 2
    neutral = np.zeros(len(s.words))
    weights = (sqrt(x), sqrt(1 - x))
    for a, va in zip(path[:2], weights, strict=True):
        for b, vb in zip(path[-1:-3:-1], weights, strict=True):
            neutral[at(s, a, b)] = va * vb
    pair = np.zeros_like(neutral)
    pair[at(s, *path[:2])] = 1
    return neutral, pair


def terminal(s, path, v):
    """Collect both signs and the entire complement on the same initial bank."""
    # Bring the right inner slot next to the left inner slot by full swaps.
    # All charged alternatives carry their reciprocal writes along the route.
    slots = list(path)
    for j in range(len(path) - 3, 1, -1):
        edge = s.edges.index((path[j], path[j + 1]))
        v = v[s.swaps[edge]]
        slots[j], slots[j + 1] = slots[j + 1], slots[j]
    assert slots[2] == path[-2]
    # Require the left outside occupied and the right outside and relays vacant.
    a, b = v[at(s, path[0], path[2])], v[at(s, path[0], path[1])]
    plus, minus = abs(a + b) ** 2 / 2, abs(a - b) ** 2 / 2
    return np.array([plus, minus, 1 - plus - minus])


def simulate(s, path, k, *, copied=False, rate=RATE, field=CHI, common=0.0):
    neutral, pair = prepare(s, path, k)
    if rate == RATE and field == CHI and not common:
        def evolve(v):
            return s.evolve(1, v)
    else:
        # Keep the original preparation, priority, terminals and charge alphabet.
        h = np.diag(field * np.sum(np.square(s.fluxes), axis=1))
        identity = np.eye(len(s.words))
        for edge in s.layers[0]:
            h += rate * (identity - identity[s.swaps[edge]])
        h += np.diag([common * w.count(5) for w in s.words])
        u = expm(-1j * h)

        def evolve(v):
            return u @ v

    if copied:
        p = (terminal(s, path, evolve(neutral)) + terminal(s, path, evolve(pair))) / 2
        return [p, p]
    return [
        terminal(s, path, evolve((neutral + z * pair) / sqrt(2)))
        for z in (1, 1j)
    ]


def sample(rng, probabilities):
    # Round independently of platform BLAS before generating the simulated counts.
    freq = [round(float(p), 12) for p in probabilities[:-1]]
    return rng.multinomial(TRIALS, [*freq, 1 - sum(freq)]).tolist()


def mean(row, weights):
    if (len(row) != len(weights) or sum(row) != TRIALS
            or any(type(n) is not int or n < 0 for n in row)):
        raise ValueError("Incomplete terminal counts")
    return sum(a * b for a, b in zip(row, weights, strict=True)) / TRIALS


def phase(bank):
    """Read only the two terminal signs. The comparison uses the principal arc."""
    x, y = [mean(row, (1, -1, 0)) for row in bank]
    if x <= ERROR or hypot(x, y) <= sqrt(2) * ERROR:
        raise ValueError("No resolved phase on the positive-real half plane")
    return atan2(y, x), asin(sqrt(2) * ERROR / hypot(x, y))


def infer(first, second):
    """Two separation readings fix slope, intercept and the inferred exchange."""
    a, u = phase(first)
    b, v = phase(second)
    slope, ds = b - a, u + v
    gap, dg = 2 * a - b, 2 * u + v
    if slope <= ds or gap <= dg:
        raise ValueError("No positive resolved gap and field price")

    def exchange(s, h):
        return (s * s / h - h) / 4

    g = exchange(slope, gap)
    gl = exchange(slope - ds, gap + dg)
    gh = exchange(slope + ds, gap - dg)
    if not 0 < gl < gh < pi / 2:
        raise ValueError("Outside calibrated contact branch")
    # Duhamel gives |delta p| <= 2 ||delta H|| after removing a common price.
    leak = (g * sin(hypot(g, slope / 2)) / hypot(g, slope / 2)) ** 2
    dl = 2 * max(gh - g, g - gl) + ds
    return dict(
        slope=[slope - ds, slope + ds],
        endpoint_pair=[gap - dg, gap + dg],
        exchange=[gl, gh],
        next_loss=[leak - dl, leak + dl],
        by_split={
            str(k): [hypot(2*gh, (slope-ds)*k/3) - 2*gh,
                     hypot(2*gl, (slope+ds)*k/3) - 2*gl]
            for k in (1, 3)
        },
    )


def read(mounted=False):
    info, links = wiring(mounted)
    rng = np.random.default_rng(SEED)
    setups = {}
    observations = []
    for length, route in enumerate(PATHS, 1):
        path, branches = route
        records = []
        for k in range(4):
            s = book(links, route, k)
            setups[length, k] = s
            signs = [sample(rng, p) for p in simulate(s, path, k)]
            records.append(dict(outer=k, signs=signs))
        observations.append(dict(
            path=list(path), branches=[list(b) for b in branches],
            contacts=[list(e) for e in s.edges], priority=[links[e] for e in s.edges],
            records=records,
        ))
    fit = infer(*(row["records"][0]["signs"] for row in observations[:2]))
    controls = {}
    for key, change in (
        ("copied", dict(copied=True)),
        ("half_exchange", dict(rate=RATE / 2)),
        ("no_field", dict(field=0.0)),
    ):
        controls[key] = [
            [sample(rng, p) for p in simulate(setups[j, 0], route[0], 0, **change)]
            for j, route in enumerate(PATHS, 1)
        ]
    # Only two lower reports are possible. With both on the left the entire
    # word is fixed. Count any other outcome as loss of the sharp separation.
    loss = []
    for k in range(4):
        s = setups[1, k]
        _, v = prepare(s, PATHS[0][0], k)
        left = set(PATHS[0][0][:2])
        p = sum(float(prob) for word, prob in s.distribution(2, v).items()
                if any(word[s.owners.index(a)] != 5 for a in left))
        loss.append(sample(rng, [p, 1-p]))
    return dict(
        source=info, seed=SEED, trials=TRIALS, error=ERROR, observations=observations,
        fit=fit, controls=controls, loss=loss, electron_rest_energy=None,
    )


def check_replay(actual, saved):
    """Allow one simulated event to change bins across the entire control bank."""
    # Even at exactly (.3125, .3125, .375), NumPy multinomial draws at
    # 2**46 trials can differ by one event across platforms. Each row must
    # keep its total, so one reassignment costs exactly two in L1.
    controls = actual["controls"]
    reference = saved["controls"]
    if controls.keys() != reference.keys():
        raise ValueError("Changed simulated controls")
    distance = 0
    for name, panels in controls.items():
        for panel, expected in zip(panels, reference[name], strict=True):
            for row, original in zip(panel, expected, strict=True):
                for counts in (row, original):
                    mean(counts, (1, -1, 0))
                distance += sum(abs(a - b) for a, b in zip(row, original, strict=True))
    if distance > 2:
        raise ValueError("More than one reassigned control event")
    # Retain the usual strict count comparison for every observation and loss.
    check(actual | {"controls": reference}, saved)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = read(args.mounted)
    out = Path(__file__).with_suffix(".json")
    if args.write:
        out.write_text(json.dumps(record, indent=2) + "\n")
    check_replay(record, json.loads(out.read_bytes()))
    print(out.name, "verified")
