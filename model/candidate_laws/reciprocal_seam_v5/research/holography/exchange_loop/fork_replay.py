"""Fresh six-station releases with the Collider gate and independently checked rates."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import coherence, fork, replay, source

OUTPUT = Path(__file__).with_name("fork.json")
N = 2**40
SEED = 7901118787


def selected(word):
    return fork.negative(word) == (0, 4)


def shots(raw):
    return [e for e in raw["opened"] if selected(e["word"])] + raw["paired"]


def cases(events):
    for event in events:
        yield event | {"angle": [1, 0]}
    for w in fork.representatives():
        word, fields = fork.launch(w)
        for z in fork.CONTROLS:
            yield dict(word=word, fields=fields, angle=[z.real, z.imag])


def standard(event):
    """Simulator audit only. Compare against this answer after the prediction."""
    word = event["word"]
    interior = [word[k] for k in (1, 2, 3, 5)]
    relabel = {x: j + 1 for j, x in enumerate(dict.fromkeys(x for x in interior if x != 4))}
    return tuple(relabel.get(x, 4) for x in interior), complex(*event["angle"])


def expected(event):
    w, z = standard(event)
    row = fork.calibrate(w)
    pairs, late = row.predict(z)
    return np.r_[row.early.ravel(), pairs, late]


def draws(index, rates):
    rng = np.random.default_rng([SEED, index])
    return rng.binomial(N, np.round(rates, 10)).tolist()


def crossing_draws(index, rates):
    return draws(2**16 + index, rates[:3]) + draws(2**17 + index, rates[3:])


def audit_probe(root):
    probe = []
    for w, z in coherence.EXAMPLE:
        word, fields = fork.launch(w)
        probe.append(dict(word=word, fields=fields, z=[z.real, z.imag]))
    request = [dict(probe=probe, angle=[s, 0]) for s in (1, -1)]
    answers = replay.run(root, "fork.mjs", request)
    for mark in (0, 1):
        delta = float(coherence.counterexample(mark))
        for sign, row in zip((1, -1), answers, strict=True):
            if abs(row[2 * mark] - row[2 * mark + 1] - sign * delta) > 1e-12:
                raise ValueError("Check the coherent control and its sign reversal")


def digest(values):
    return sha256(json.dumps(values, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def experiment(root, raw):
    audit_probe(root)
    subjects = list(cases(shots(raw)))
    runs = replay.run(root, "fork.mjs", subjects)
    counts, crossings = [], []
    for i, (event, rates) in enumerate(zip(subjects, runs, strict=True)):
        predicted = expected(event)
        actual = np.r_[np.ravel(rates["early"]), rates["pairs"], np.ravel(rates["late"])]
        np.testing.assert_allclose(actual, predicted, atol=1e-12, rtol=0)
        counts.append(draws(i, actual))
        if counts[-1] != draws(i, predicted):
            raise ValueError("Check rounding across implementations")
        w, z = standard(event)
        expected_crossing = (fork.calibrate(w).crossing @ [1, z]).real
        np.testing.assert_allclose(rates["crossing"], expected_crossing, atol=1e-12, rtol=0)
        crossings.append(crossing_draws(i, rates["crossing"]))
        if crossings[-1] != crossing_draws(i, expected_crossing):
            raise ValueError("Check rounding of the joint return")
    # Keep every opening index, plus full counts for the fresh two-negative
    # openings. Commit to all inputs and all other detector draws by digest.
    summary = {k: v for k, v in raw.items() if k not in ("opened", "paired", "pilot")}
    summary["opened"] = [e["shot"] for e in raw["opened"]]
    summary["paired"] = [e["shot"] for e in raw["paired"]]
    summary["primary_sha256"] = digest(raw)
    summary["copies"] = N
    summary["blocks"] = len(counts)
    summary["counts_sha256"] = digest(counts)
    summary["crossings_sha256"] = digest(crossings)
    fresh = (e for e in raw["opened"] if selected(e["word"]))
    summary["fresh"] = {str(e["shot"]): counts[i] for i, e in enumerate(fresh)}
    summary["crossings"] = {key: crossings[i] for i, key in enumerate(summary["fresh"])}
    return summary


def render(summary):
    """Keep each supplied count row together and chunk long lists of shot IDs."""
    entries = []
    for k, value in summary.items():
        if isinstance(value, dict):
            rows = [f'    "{key}": {json.dumps(row)}' for key, row in value.items()]
            text = "{\n" + ",\n".join(rows) + "\n  }"
        elif isinstance(value, list):
            rows = [json.dumps(value[i:i+10])[1:-1] for i in range(0, len(value), 10)]
            text = "[\n    " + ",\n    ".join(rows) + "\n  ]"
        else:
            text = json.dumps(value)
        entries.append(f'  "{k}": {text}')
    return "{\n" + ",\n".join(entries) + "\n}\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    primary = replay.run(args.collider, "openings.mjs", source.registration(True))
    result = experiment(args.collider, primary)
    if args.write:
        OUTPUT.write_text(render(result), encoding="utf-8", newline="\n")
    elif OUTPUT.read_text(encoding="utf-8") != render(result):
        raise ValueError("Replayed detector counts differ")
