"""Summarize the first new meter forecasts separately from the route score."""

import json
import numpy as np
from .read import HERE, ROOT
from .. import records, response


def run():
    test = json.loads((HERE / "result.json").read_bytes())
    weights = []
    signed = []
    rows = {}
    for name, i, tape in records.cases(ROOT):
        row, _ = response.read(name, i, tape)
        rows[name] = row
        case = test["cases"][name]
        if "actual" not in case:
            continue
        prediction = case["actual"]["next"]
        signed.append((1 if case["truth"] == "a" else -1) * prediction["score"])
        weights.append(prediction["gap"])
    gap = float(np.linalg.norm(weights))
    return dict(
        manifest=test["manifest"],
        next=dict(
            n=len(weights),
            gap=gap,
            expected=gap / 2,
            score=float(np.dot(weights, signed) / gap),
            log_likelihood_ratio=float(np.dot(weights, signed)),
        ),
        priority=response.total(list(rows.values())),
        individual={n: response.total([row]) for n, row in rows.items()},
    )


if __name__ == "__main__":
    data = run()
    (HERE / "forward.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
    print(data["next"], data["priority"])
