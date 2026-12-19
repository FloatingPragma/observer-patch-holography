"""Measure work in each complete quiet settlement after both delivery checks."""

from pathlib import Path
import json

import numpy as np

from . import paths, prices

HERE = Path(__file__).parent


def score(info, tape):
    mesh, f, trips = paths.masks(info, tape["lab"])
    data = dict(writes=len(f), all=prices.measure(mesh, tape, f, f.astype(float)))
    for name, events in trips.items():
        selected = paths.selected(f, mesh, events)
        result = prices.measure(
            mesh, tape, f, selected, events if name == "reverse" else None
        )
        data[name] = dict(
            returns=len(events), digest=paths.past.digest(events), **result
        )
    return data


def totals(cases):
    def pool(lines):
        if "se" in lines[0]:
            return prices.reading(
                sum(row["value"] for row in lines), sum(row["se"] ** 2 for row in lines)
            )
        out = {}
        for key, value in lines[0].items():
            if isinstance(value, dict):
                out[key] = pool([r[key] for r in lines])
            elif key in ("writes", "returns", "moves", "gauss"):
                out[key] = sum(r[key] for r in lines)
        return out

    return pool(cases)


def run():
    from ..records import ROOT, booking, cases

    reports = {}
    for key, info, tape in cases():
        if key.endswith("/quiet"):
            reports[key] = score(info, tape)
    policies = sorted({key.split("/")[0] for key in reports})
    if policies != ["shuttle", "spindle"]:
        raise ValueError("comparison missing")
    for p in policies:
        starts = {k.split("/")[1] for k in reports if k.startswith(p + "/")}
        if starts != {f"L2-{s}" for s in range(114093, 121094, 1000)}:
            raise ValueError("incorrect quiet panel")
    pooled = {
        p: totals([row for key, row in reports.items() if key.startswith(p + "/")])
        for p in policies
    }
    return dict(
        manifest=booking.digest(ROOT / "manifest.json"), cases=reports, pooled=pooled
    )


if __name__ == "__main__":
    data = run()
    (HERE / "work.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    for policy, summary in data["pooled"].items():
        for cut in ("all", "hold", "whole", "reverse"):
            row = summary[cut]
            print(
                policy,
                cut,
                row.get("returns"),
                row["moves"],
                np.round(
                    [
                        [row[p][m]["value"], row[p][m]["se"]]
                        for m in ("electric", "joint")
                        for p in ("first", "mid")
                    ],
                    4,
                ),
            )
