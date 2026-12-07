"""Read two incoming repair choices despite the freely ringing earlier writes."""

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from random import Random

import sympy as sp

from ....electric import repair_terms, swap_term
from . import measure as spectrum
from ..central_capacity import measure as cap

OUTPUT = spectrum.HERE / "stream.json"
WORDS = tuple(product((-1, 1), repeat=2))
EPS = F(1, 10**8)


def filter_weights(fit):
    # Convert the measured centred-difference polynomial to a causal filter
    # in the unit delay z. Its leading coefficient is one.
    z = sp.symbols("z")
    d = 2 - z - 1 / z
    expr = sp.Poly(sp.cancel(-(z**3) * (d**3 - fit[0] * d**2 + fit[1] * d - fit[2])), z)
    return [F(expr.nth(i)) for i in range(7)]


def read_words(trace, weights, signatures):
    decoded = []
    t = 6
    while t + 1 < len(trace):

        def innovation(j):
            return sum(c * trace[j - i] for i, c in enumerate(weights))

        first = innovation(t)
        if abs(first) < 1:
            t += 1
            continue
        second = innovation(t + 1)
        box = EPS * sum(map(abs, weights))
        candidates = [
            w
            for w, (a, b) in signatures.items()
            if abs(a - first) <= box and abs(b - second) <= box
        ]
        if len(candidates) != 1:
            raise ValueError("Unrecognized pair of signed increments")
        decoded.append((t, candidates[0]))
        t += 8  # Past the six-tap tail and the end of this word's comparison.
    return decoded


def issue(field, stocks, rings, word):
    current = stocks.copy()
    for j, turn in enumerate(word):
        face = rings[2 * j]
        home = cap.HOMES[j]
        i = face.index(home)
        loop = face[i:] + face[:i]
        if turn < 0:
            loop = [home, *reversed(loop[1:])]
        for u, v in cap.edges(loop):
            term = swap_term(current[u], current[v], field.read(u, v))
            current[u], current[v] = term.left, term.right
            field.apply_term(u, v, term)
    assert current == stocks


def run():
    sample = json.loads(cap.RAW.read_text())
    graph, seams, rings, rim, c, k, _ = cap.survey(sample)
    stocks, ref = cap.calibration(graph, seams, rings, rim, c, k)

    def new(w):
        return cap.write(graph, seams, rings, ref, stocks, w)

    spec = json.loads(spectrum.OUTPUT.read_text())
    weights = filter_weights(tuple(map(sp.Rational, spec["cubic_coefficients"])))
    signatures = [{}, {}]
    for w in WORDS:
        for i, trace in enumerate(cap.local_trace(new(w), 2)):
            signatures[i][w] = (trace[0], trace[1] + weights[1] * trace[0])
    gaps = [
        min(
            max(abs(a - b) for a, b in zip(s[u], s[v]))
            for u in WORDS
            for v in WORDS
            if u != v
        )
        for s in signatures
    ]
    error = EPS * sum(map(abs, weights))
    assert min(gaps) > 2 * error
    assert all(abs(a) == 2 for s in signatures for a, _ in s.values())

    # Two separately prepared strict repairs provide the observed source bits.
    probs = Counter()
    for term in repair_terms(0, 6):
        probs[term.flux] += F(term.amplitude) ** 2
    assert probs == {0: F(1, 2), -3: F(1, 2)}
    rng = Random(282026)
    launches = {}
    source_outcomes = {}
    for t in (10, 18, 29, 38, 51, 59, 73, 83):
        source_outcomes[t] = [rng.choice((0, -3)) for _ in cap.HOMES]
        launches[t] = tuple(1 if flux == -3 else -1 for flux in source_outcomes[t])
    assert set(launches.values()) == set(WORDS)

    def replay(commands, omit_calibration=False):
        # Previous unannounced circulation, retained throughout. Each local
        # baseline is the actual free service at that tap, with no blank copy.
        field = new((1, -1) if not omit_calibration else (0, 0))
        traces = [[], []]
        for j in range(95):
            if j in commands:
                issue(field, stocks, rings, commands[j])
            for t, part in zip(traces, cap.local_trace(field, 1)):
                t.extend(part)
        return traces

    records = replay(launches)
    for i, tr in enumerate(records):
        assert read_words(tr, weights, signatures[i]) == list(launches.items())
        # Maximum signed perturbations on the individual recorded increments.
        noisy = [x + ((-1) ** (i + j)) * EPS for j, x in enumerate(tr)]
        assert read_words(noisy, weights, signatures[i]) == list(launches.items())
    for i, tr in enumerate(replay({})):
        assert any(tr) and not read_words(tr, weights, signatures[i])
    delayed = {t + 1: w for t, w in launches.items()}
    for i, tr in enumerate(replay(delayed, True)):
        assert read_words(tr, weights, signatures[i]) == list(delayed.items())
    return dict(
        manifests_sha256=spec["manifests_sha256"],
        filter_weights=list(map(str, weights)),
        native_source_flux_probabilities={str(k): str(v) for k, v in probs.items()},
        per_increment_error=str(EPS),
        max_filtered_error=str(error),
        minimum_word_gap=list(map(str, gaps)),
        source_outcomes=source_outcomes,
        local_launch_words=[[t, list(w)] for t, w in launches.items()],
        records=[[str(x) for x in r] for r in records],
        templates=[
            [dict(word=list(w), signature=list(map(str, s[w]))) for w in WORDS]
            for s in signatures
        ],
        recovered_bits_per_pair=2,
        matched_words=2 * len(launches),
        raw_samples_per_receiver=len(records[0]),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    result = json.loads(json.dumps(run()))
    if args.write:
        OUTPUT.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(OUTPUT.read_text()):
        raise SystemExit("Published local stream differs")
    print(
        "Verified both unsigned-age receivers recover every new signed word in the stream."
    )
