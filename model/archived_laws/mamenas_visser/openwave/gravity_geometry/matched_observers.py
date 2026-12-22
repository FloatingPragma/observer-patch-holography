"""Forecast the independent clock experiment from the spatial entropy observers' raw words."""

import json
import math
from pathlib import Path

from common import result

HERE = Path(__file__).resolve().parent


def compare():
    entropy = json.loads((HERE / "spatial_stationarity/all-histories.json").read_text())
    clocks = json.loads((HERE / "row27_metric/records.json").read_text())
    assert clocks["native_schedule"] == [[0, 5], [0, 7], [1, 5], [1, 7]]
    step = entropy["input_perturbation"]
    assert clocks["source_arms"] == [-step, 0, step]
    receipts = []
    for index, counts in enumerate(entropy["mixture_interior_counts"]):
        words = [
            sum(n for plane in word for row in plane for n in row) for word in counts
        ]
        n = sum(words)
        assert len(words) == 16 and n == entropy["held_mixture_per_source"]
        outside = [sum(words[j * 4 : (j + 1) * 4]) for j in range(4)]
        # A unit of the receiver's native clock elapses for each local negative booking.
        mean_ticks = (outside[1] + outside[2] + 2 * outside[3]) / n
        # A simultaneous 99% bound for mean ticks/2 and the two tag rates in each arm.
        width = math.sqrt(math.log(2 * 6 / 0.01) / (2 * n))
        clock = clocks["timing"][2 * index]
        assert clock["t"] == (-step, step)[index]
        forecasts = []
        for slot, tag in enumerate((1, 3)):
            probability = outside[tag] / n
            # After any failed cycle, the observer restarts with an independent source copy.
            # The recurrence gives E[ticks to return] = E[ticks per cycle] / P(return).
            bound = [
                (mean_ticks - 2 * width) / (probability + width),
                (mean_ticks + 2 * width) / (probability - width),
            ]
            meter = clock["tags"][slot]
            held = meter["simultaneous_99"]
            assert max(bound[0], held[0]) <= min(bound[1], held[1])
            assert bound[0] <= meter["exact"] <= bound[1]
            forecasts.append(
                dict(
                    exterior_word=clocks["exterior_word_order"][tag],
                    sign_probability=probability,
                    forecast_ticks=mean_ticks / probability,
                    forecast_99=bound,
                    separately_stopped_ticks=meter["estimated"],
                    stopped_99=held,
                )
            )
        receipts.append(
            dict(
                source=clock["t"],
                screens=n,
                sign_counts=outside,
                mean_ticks_per_cycle=mean_ticks,
                tags=forecasts,
            )
        )
    ratios = []
    for slot in range(2):
        lower = receipts[0]["tags"][slot]["forecast_99"]
        upper = receipts[1]["tags"][slot]["forecast_99"]
        ratios.append([upper[0] / lower[1], upper[1] / lower[0]])
    assert ratios[0][1] < 1 < ratios[1][0]
    return dict(
        entropy_word_clock_forecasts=receipts,
        forecast_source_ratios_99=ratios,
        minimum_uniform_ratio_error_99=(ratios[1][0] - ratios[0][1]) / 2,
    )


if __name__ == "__main__":
    result("matched-observers", compare())
