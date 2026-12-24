"""Score all new standalone settlements with both arms on the same controls."""

import argparse
import json
from pathlib import Path

import numpy as np

from .. import clock_trial, trial_booking
from . import archive, generate, pair


def cases(base):
    books = {}
    for name in generate.ARMS:
        location = base / name / "manifest.json"
        if location.read_bytes() != (generate.HERE / f"{name}.json").read_bytes():
            raise ValueError("changed run")
        books[name] = json.loads(location.read_bytes())
        if tuple(books[name]) != generate.KEYS:
            raise ValueError("unexpected booking")
    for key in generate.KEYS:
        rows = [
            clock_trial.read(base / name, key, books[name][key])
            for name in generate.ARMS
        ]
        (info, tape, h), (ctrl, other, g) = rows
        if info != ctrl or tape.keys() != other.keys():
            raise ValueError("different transactions or instruments")
        for field, signal in tape.items():
            np.testing.assert_array_equal(signal, other[field])
        np.testing.assert_array_equal(h != 0, g != 0)
        yield key, info, tape, (h, g)


def run(base):
    results = {name: {} for name in generate.ARMS}
    seals = {
        name: trial_booking.digest(generate.HERE / f"{name}.json")
        for name in generate.ARMS
    }
    for key, info, tape, readings in cases(base):
        pred = pair.predict(info, tape)
        for j, name in enumerate(generate.ARMS):
            s = pair.score(pred, readings[j], j)
            results[name][key] = s
            print(name, key, s["encounters"], s["log_e"], flush=True)
    return dict(
        kernel=generate.standalone.KERNEL,
        manifest=seals,
        critical=archive.THRESHOLD,
        groups={k: archive.pool(list(z.values())) for k, z in results.items()},
        cases=results,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    result = run(parser.parse_args().base)
    (generate.HERE / "matched.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
