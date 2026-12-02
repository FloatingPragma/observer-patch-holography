"""Compute and cross-check both propagators and the complete archive alphabet."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.stats import binom

from . import independent
from .measure import HERE, LAWS, PAIRS, columns, producer
from .reader import blocks, scores

INPUTS = ("passive_echo/PROTOCOL.md", "passive_echo/measure.py", "passive_echo/records.json",
          "passive_echo/verify_flight.py", "contact_deadline/measure.py")


def classify(p, error):
    if p - error > .52:
        return "COHERENT_MEASUREMENT_OPPORTUNITY"
    if p + error < .52:
        return "QUANTUM_ENVELOPE_BELOW_TARGET"
    return "UNRESOLVED_AT_TARGET"


def compute():
    records = json.loads((HERE.parent / INPUTS[2]).read_text())
    assert records["shots"] == 2**30
    main = dict(columns())
    rows, differences = [], {}
    count = 0
    target = None

    def compare(key, x, y):
        error = float(np.max(abs(np.asarray(x) - y)))
        differences[key] = max(error, differences.get(key, 0.))
        if error > 1e-10:
            raise ValueError((key, error))

    for law, strength in LAWS:
        independent_cols = dict(independent.trajectories(strength))
        for pair in PAIRS:
            for n in range(1, 5):
                states, vectors, flags = [], [], []
                for bit, source in enumerate(pair):
                    live, failures = main[law, source, n]
                    state = blocks(live, failures)
                    v, f = independent_cols[source, n]
                    # The Chebyshev generator includes +10 I for every unit of exposure.
                    compare("phase_aligned_live_amplitude", live, np.exp(10j*n) * v)
                    weights = np.r_[f, sum(abs(v[12:])**2)]
                    matrix = np.outer(v[:12], v[:12].conj())
                    compare("local_matrix_entries", state[0], matrix)
                    compare("expiration", failures, f)
                    compare("vacuum", state[1][-1], weights[-1])
                    compare("address", producer.dist(live), np.r_[abs(v[:12])**2, weights[-1]])
                    probs = np.r_[f, abs(v[:12])**2, weights[-1]]
                    labels = ([f"timeout/{k}" for k in range(1,n+1)] +
                              [f"local/{j}" for j in range(12)] + ["quiet"])
                    bank = records["banks"][law][str(pair[0])][str(n)]["one_way"][bit]
                    assert set(bank) == set(labels) and sum(bank.values()) == records["shots"]
                    observed = np.array([bank[label] for label in labels])
                    # The compatibility diagnostic uses the historical rounding allowance.
                    alpha = .01 / 20000
                    lo = binom.ppf(alpha, records["shots"], np.maximum(0, probs-1e-13))
                    hi = binom.isf(alpha, records["shots"], np.minimum(1, probs+1e-13))
                    if not np.all((lo <= observed) & (observed <= hi)):
                        raise ValueError(("archived counts", law, pair, n))
                    count += len(labels)
                    states.append(state)
                    vectors.append(v[:12])
                    flags.append(weights)
                panel, effect = scores(*states)
                dephased = [(np.diag(np.diag(r)), w) for r, w in states]
                compare("dephased_vs_classical", scores(*dephased)[0]["quantum"],
                        panel["classical"])
                compare("identical_release_vs_chance", scores(states[0], states[0])[0]["quantum"], .5)
                p = independent.optimal(*vectors, *flags)
                compare("quantum", panel["quantum"], p)
                d = abs(vectors[0])**2 - abs(vectors[1])**2
                compare("classical", panel["classical"],
                        .5 + .25*(abs(d).sum() + abs(flags[0]-flags[1]).sum()))
                compare("published", panel["published"], .5*(1+d[1]))
                budget = independent.success_error(n) + abs(panel["quantum"] - p)
                verdict = classify(panel["quantum"], budget)
                rows.append(dict(law=law, pair=list(pair), tick=n, **panel,
                                 coherence_gain=panel["quantum"]-panel["classical"],
                                 success_error=budget, verdict=verdict))
                if target is None and verdict == "COHERENT_MEASUREMENT_OPPORTUNITY":
                    target = dict(law=law, pair=list(pair), tick=n,
                                  zero_on_flags=(flags[0] >= flags[1]).tolist(),
                                  real=effect.real.tolist(), imag=effect.imag.tolist())
    files = [HERE.parent / p for p in INPUTS] + [independent.EDGE]
    root = HERE.parents[3]
    return dict(base="510edb6e295ec493b6bcfefeede1e7c74e317ff1",
                inputs={str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in files}, panels=rows, first_effect=target,
                archive_bins=count, max_absolute_differences=differences)


def replay(expected, actual):
    if isinstance(expected, dict):
        assert expected.keys() == actual.keys()
        for key in expected:
            replay(expected[key], actual[key])
    elif isinstance(expected, list):
        for x, y in zip(expected, actual, strict=True):
            replay(x, y)
    elif isinstance(expected, float):
        np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=0)
    else:
        assert actual == expected


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", type=Path)
    args = parser.parse_args()
    result = compute()
    if args.record:
        with args.record.open("x") as out:
            json.dump(result, out, indent=2, allow_nan=False)
            out.write("\n")
    else:
        replay(json.loads((HERE / "results.json").read_text()), result)
    print(len(result["panels"]), "panels;", result["archive_bins"], "archived bins")
