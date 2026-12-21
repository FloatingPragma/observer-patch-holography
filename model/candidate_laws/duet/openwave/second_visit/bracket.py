"""Clock comparison on the same shared returns, retaining the stopping bias."""

import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.openwave.second_visit import sample, visit
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")


def summarize(values):
    q, r, a, b = values.T
    d = json.loads(visit.OUT.read_text())["calibration"]["readings"]["upper"]
    diff = q - r
    data = {
        "questions": diff - 0.8,
        "second_moment": diff**2 - 170 / 165 * r - 0.48,
        "ready": a - d * r - 0.8,
        "marks_6": b - 165 / (65 * d),
    }
    result = dict(
        size=len(q),
        totals=values.sum(axis=0).tolist(),
        variance=float(np.var(diff)),
        variance_forecast=float(170 / 165 * r.mean() - 0.16),
        question_ratio=float(q.sum() / r.sum()),
        adjusted_ratio=float((q.sum() - 0.8 * len(q)) / r.sum()),
    )
    for key, x in data.items():
        result[key] = dict(
            residual=float(x.mean()), se=float(x.std(ddof=1) / np.sqrt(len(x)))
        )
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    original = json.loads(sample.OUT.read_text())
    ordered = []
    records = {}
    for s in (1, -1):
        clocks = np.zeros((sample.N, 5), int)
        rows, checked = sample.panel(s, clocks=clocks)
        assert checked == original["audit_settings"][int(s < 0)]
        ordered += rows
        # No reading of 0 at a distant cancellation enters the comparison.
        valid = clocks[clocks[:, 4] == 1, :4]
        records[str(s)] = summarize(valid)
    assert ordered == original["rows"]
    combined = np.sum([np.array(v["totals"]) for v in records.values()], axis=0)
    n = sum(v["size"] for v in records.values())
    return dict(
        arms=records,
        pooled=dict(
            size=n,
            totals=combined.tolist(),
            excess=float((combined[0] - combined[1]) / n),
            question_ratio=float(combined[0] / combined[1]),
            adjusted_ratio=float((combined[0] - 0.8 * n) / combined[1]),
        ),
    )


def verify():
    result = collect()
    assert same(result, json.loads(OUT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        results = collect()
        OUT.write_text(json.dumps(results, indent=2) + "\n")
    else:
        results = verify()
    print(results)
