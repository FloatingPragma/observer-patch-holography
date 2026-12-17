"""Collider preparation, unrounded probability audit and aggregate detector draws."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from ....base.electric import CHARGE_THIRDS
from . import amplitude, source

HERE = Path(__file__).parent
OBSERVATIONS = HERE / "observations.json"
N = 2**30
ROOT_SEED = 7851106796787


def run(root, script, request):
    p = subprocess.run(["node", str(HERE / script), str(root)], input=json.dumps(request),
                       capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(p.stderr[-2000:])
    return json.loads(p.stdout)


def pairs(raw):
    return [e for e in raw["pilot"] + raw["opened"] if e["word"].count(5) == 2]


def report(event):
    return tuple(CHARGE_THIRDS[a] for a in event["word"]), tuple(event["fields"])


def controls():
    """Both extremes for unresolved pairs, plus separate supplied vacancy tests."""
    for q, fields, odd in amplitude.sectors():
        word = [{-3: 5, 0: 4, 1: 1}[x] for x in q]
        if odd:
            word[word.index(1)] = 2
        yield dict(word=word, fields=fields, odd=odd)
    for word in ([5, 0, 5, 0], [5, 4, 5, 4]):
        yield dict(word=word, fields=[0, 0, 0])


def expected(event, law):
    """For the simulator audit only. The reader fits all unresolved weights."""
    q, fields = report(event)
    def rates(odd):
        return np.array(amplitude.predictions(q, fields, odd, law))
    if event.get("odd"):
        return rates(True)
    positive = [a for a in event["word"] if CHARGE_THIRDS[a] == 1]
    if len(set(positive)) == 2:
        return (rates(False) + rates(True)) / 2
    return rates(False)


def vector(row):
    return np.array([row["pass"], *row["returns"], *sum(row["later"], [])])


def draws(launched, panel):
    """One block for each probability. The prefix failures count against the event."""
    output = []
    for case, (event, rates) in enumerate(zip(launched, panel, strict=True)):
        for j, law in enumerate(amplitude.MODELS):
            # Quantize only to make the sampler portable across builds.
            p = vector(rates[law]).round(10)
            rng = np.random.default_rng([ROOT_SEED, case, j])
            output.append(rng.binomial(N, p).tolist())
    return output


def audit(events, output):
    for event, rows in zip(events, output, strict=True):
        q, _ = report(event)
        for law, values in rows.items():
            if values["prefix"] != amplitude.offset(q):
                raise ValueError("Wrong rotation")
            np.testing.assert_allclose(vector(values), expected(event, law), atol=1e-12, rtol=0)
            np.testing.assert_allclose(values["monitored"], values["returns"][7], atol=1e-12, rtol=0)
            np.testing.assert_allclose(values["monitored"], rows["ordinary"]["monitored"],
                                       atol=1e-12, rtol=0)


def experiment(root, raw):
    events = pairs(raw)
    everything = events + list(controls())
    runs = run(root, "junction.mjs", everything)
    audit(everything, runs)
    return dict(primary=raw, copies=N, counts=draws(events, runs[:len(events)]))


def render(document):
    rows = ["{", '  "primary": {']
    for name in ("manifest", "seed", "start", "attempts", "original"):
        rows.append(f'    "{name}": {json.dumps(document["primary"][name])},')
    for name in ("pilot", "opened"):
        rows.append(f'    "{name}": [')
        rows.append(",\n".join("      " + json.dumps(x) for x in document["primary"][name]))
        rows.append("    ]," if name == "pilot" else "    ]")
    rows.extend(["  },", f'  "copies": {document["copies"]},', '  "counts": ['])
    rows.append(",\n".join("    " + json.dumps(x) for x in document["counts"]))
    return "\n".join([*rows, "  ]", "}", ""])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    primary = run(args.collider, "openings.mjs", source.registration())
    text = render(experiment(args.collider, primary))
    if args.write:
        OBSERVATIONS.write_text(text, encoding="utf-8", newline="\n")
    elif text != OBSERVATIONS.read_text(encoding="utf-8"):
        raise ValueError("Replayed detector counts differ")
