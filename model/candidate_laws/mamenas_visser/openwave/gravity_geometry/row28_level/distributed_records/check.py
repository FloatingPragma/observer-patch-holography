"""Replay distributed finite observer comparisons and three mass treatments of the same sky."""

import argparse
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import consensus  # noqa: E402
import rulers  # noqa: E402
import reliability  # noqa: E402
import waiting  # noqa: E402


def complete_screen(k):
    p = consensus.binomial(k, 1 / 3)
    q = consensus.binomial(k, 0.5)
    error = sum(min(a, b) for a, b in zip(p, q)) / 2
    m = 30 * 4**202
    return {
        "comparisons": k,
        "per_gateway_optimal_error": error,
        "log10_probability_all_parities_correct": m * math.log1p(-error) / math.log(10),
    }


def result():
    common = consensus.run()
    sky = rulers.evaluate(common["nats_per_triangle"])
    m = 30 * 4**202
    all_k = sorted(
        {
            k
            for b in sky["branches"].values()
            for k in b["all"]["durations_in_area_interval"]
        }
    )
    gate = {
        "per_duration": [
            complete_screen(k) for k in sorted({8, 23, 24, 64, 128, *all_k})
        ],
        "whole_screen_exact_threshold": reliability.reliability(m),
        "necessary_minimum_K_for_whole_screen_99pct_from_overlap_bound": math.ceil(
            math.log(m / (-2 * math.log(0.99))) / math.log(6 / 5)
        ),
    }
    return json.loads(
        json.dumps(
            {
                "distributed": common,
                "sky": sky,
                "whole_screen": gate,
                "first_observed_mark": waiting.read(),
            },
            allow_nan=False,
        ),
        parse_float=lambda s: float(format(float(s), ".11g")),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    out = result()
    path = HERE / "results.json"
    if args.write and not path.exists():
        path.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n")
    if out != json.loads(path.read_bytes()):
        raise ValueError("A survey, instrument or astronomical result changed")
    large = out["distributed"]["formation"]["boards"][-1]
    print(
        f"Held sphere: {large['odd']}/{large['independent_cycles']} odd consistency cycles."
    )
    for name, branch in out["sky"]["branches"].items():
        test = branch["all"]
        print(
            f"{name}: {test['rows']} sky samples, level offset {test['level_minus_mean_SD']:.4f} posterior SD, finite-duration area matches {test['durations_in_area_interval']}."
        )
