"""Check a separate full NumPy execution, retaining the standalone data as primary."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from ...unison import observer
from .. import law
from . import generate, matched, pair, price, surface


def execute(task):
    key, name, expected, meter, answers = task
    run = law.settle if name == "spindle" else law.loom.simulate
    log, tape, versions = run(2, int(key.split("-")[1]))
    rows = [
        observer.delivered(log, tape, versions, h, corner_bundle=True) for h in (0, 319)
    ]
    info, y, signs, _ = rows[0]
    if info != expected or rows[1][0] != expected:
        raise ValueError("transaction mismatch")
    np.testing.assert_array_equal(signs, rows[1][2])
    np.testing.assert_array_equal(signs != 0, answers != 0)
    fields = {}
    for col in y:
        np.testing.assert_array_equal(y[col], rows[1][1][col])
        err = np.abs(y[col] - meter[col])
        fields[col] = dict(prefix=float(err[: pair.WIDTH].max()), all=float(err.max()))
    np.testing.assert_array_equal(y["lo"] > y["hi"], meter["lo"] > meter["hi"])
    change = signs != answers
    score = (
        surface.combine(list(surface.read(info, y).values()))
        if name == "spindle"
        else {}
    )
    return (
        name,
        key,
        dict(
            writes=len(signs),
            fields=fields,
            prefix_changed=int(change[: pair.WIDTH].sum()),
            all_changed=int(change.sum()),
            price={k: price.comparison(score[k]) for k in surface.cap.METHODS if score},
        ),
    )


def run(base):
    jobs = (
        (key, arm, info, tape, signs[i])
        for key, info, tape, signs in matched.cases(base)
        for i, arm in enumerate(generate.ARMS)
    )
    results = {arm: {} for arm in generate.ARMS}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for name, key, row in pool.map(execute, jobs):
            print(name, key, row["all_changed"], flush=True)
            results[name][key] = row
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    data = run(p.parse_args().base)
    (generate.HERE / "replay.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
