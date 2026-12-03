"""Reduce the deposited detector counts using measured mixer calibrations only."""

import json
from math import acos, cos, log, pi, sin, sqrt
from pathlib import Path


def intersect(first, second):
    return max(first[0], second[0]) <= min(first[1], second[1])


def time_band(cosine, lag):
    lo, hi = max(-1, cosine[0]), min(1, cosine[1])
    extrema = [lo, hi]
    for j in range(1, lag):
        x = cos(j * pi / lag)
        if lo <= x <= hi:
            extrema.append(x)
    ys = [cos(lag * acos(x)) for x in extrema]
    return min(ys), max(ys)


def read_record(record):
    shots = record["shots_per_read"]
    count = record["all_comparisons"]
    eps = sqrt(2 * log(2 * count / record["simultaneous_failure_allowance"]) / shots)

    def interval(clicks, signed=True):
        p = clicks / shots
        lo, hi = max(0, p - eps / 2), min(1, p + eps / 2)
        return (2 * lo - 1, 2 * hi - 1) if signed else (lo, hi)

    a, b = [
        interval(r["transfer_count"], False)
        for r in record["co_scheduled_hand_and_mixer_controls"]["head_mixer"]
    ]
    kept = wrong = 0
    for panel in record["panels"]:
        rows = panel["every_principal_winding"]
        for row, next_row in zip(rows, rows[1:] + rows[:1], strict=True):
            raw = row["raw_positive_counts"]
            s = interval(raw["shift_X"])
            kind = panel["name"]
            if kind == "mixed":
                same = (sqrt((1 - a[1]) * (1 - b[1])), sqrt((1 - a[0]) * (1 - b[0])))
                cross = (sqrt(a[0] * b[0]), sqrt(a[1] * b[1]))
                products = [weight * value for weight in cross for value in s]
                c = same[0] - max(products), same[1] - min(products)
            elif kind == "one_mixer":
                c = sqrt(1 - b[1]), sqrt(1 - b[0])
            elif kind == "exchange":
                c = s
            elif kind == "repair":
                c = (1, 1)
            else:
                raise ValueError(kind)
            for lag, clicks in enumerate(raw["time_X_1_2_3"], start=1):
                assert intersect(time_band(c, lag), interval(clicks)), (
                    panel["sites"],
                    kind,
                    lag,
                )
                if kind == "mixed":
                    local = panel[
                        "localized_birth_receiver_positive_XY_by_lag_and_dimer"
                    ][lag - 1]
                    k = 2 * pi * row["emitter_winding"] / len(local)
                    total = sum(
                        cos(k * r) * (2 * x / shots - 1)
                        - sin(k * r) * (2 * y / shots - 1)
                        for r, (x, y) in enumerate(local)
                    )
                    assert (
                        abs(total - (2 * clicks / shots - 1))
                        <= (1 + sqrt(len(local))) * eps
                    )
            kept += 1
            if kind in ("mixed", "exchange"):
                other = next_row["raw_positive_counts"]["time_X_1_2_3"][0]
                assert not intersect(time_band(c, 1), interval(other)), (
                    panel["sites"],
                    kind,
                )
                wrong += 1
    assert (kept, wrong) == (80, 40)
    return kept, wrong


if __name__ == "__main__":
    path = Path(__file__).with_name("cycle-phase-control.json")
    kept, wrong = read_record(json.loads(path.read_text()))
    print(
        f"Independently recounted {kept} lines at three lags, including 60 localized-source comparisons. Rejected {wrong} shifted pairings."
    )
