"""Apply the fixed energy comparison to the separate paired clock panels."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

from ..wall_clock import replication
from . import drive, floor

LIMIT = norm.isf(0.01 / (99 * 8))


def case(args):
    key, books, info, tape, _, _ = replication.deliveries(args)
    row = floor.evaluate(info, tape)
    print(key, row["ball"]["combined"]["z"], flush=True)
    return key, (books, row)


def summary(rows):
    out = floor.pool(list(rows.values()), LIMIT)
    for method in ("paired", "combined"):
        reports = [r["ball"][method] for r in rows.values()]
        out["all_" + method] = (
            np.sum([r["value"] for r in reports], axis=0)
            / np.sqrt(np.sum([r["variance"] for r in reports], axis=0))
        ).tolist()
    return out


def run(root, workers):
    with ProcessPoolExecutor(workers) as pool:
        result = replication.combine(
            dict(pool.map(case, replication.tasks(root))), summary
        )
    result.pop("calibration")
    result.pop("cut")
    result["limit"] = LIMIT
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    result = run(args.root, args.workers)
    (drive.HERE / "validation.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    print(result["pool"])
