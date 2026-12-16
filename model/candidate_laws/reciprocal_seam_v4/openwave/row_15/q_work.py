"""Exchange costs and controlled sign measurements on the Q release."""

import json
from fractions import Fraction as F
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
SOURCE = OUT.parents[1] / "row_26/q_release.json"
WORDS = ("AD", "AC", "BD", "BC")


def trial(s, signals):
    """s = mean product of the two full exchange signs at the switch."""
    n_odd = [(1 + s) / 4, (1 - s) / 2, (1 + s) / 4]
    high = n_odd[0] + n_odd[2]
    output = [(1 - high) / 2, high / 2, high / 2, (1 - high) / 2]

    def mean(key):
        return sum(p * F(signals[w][key]) for w, p in zip(WORDS, output, strict=True))

    return {
        "sign_product": s,
        "n_odd_0_1_2": n_odd,
        "switch_on_mean_over_g": sum(12 * n * p for n, p in enumerate(n_odd)),
        "switch_on_variance_over_g_squared": sum(
            (12 * n - 12) ** 2 * p for n, p in enumerate(n_odd)
        ),
        "sharp_then_variance_over_g_squared": 72,
        "restart_BC_exchange_over_g": 6 * high,
        "high_unread": high,
        "high_product_only": high,
        "high_total_only": n_odd[0],
        "high_both_signs": F(1, 2),
        "mean_Q_first": mean("stored"),
        "shifted_Q_first": mean("shifted_energy"),
    }


def report():
    data = json.loads(SOURCE.read_text())
    cases = {
        "minus": F(-1, 2),
        "AD": F(0),
        "plus": F(1, 2),
        "phase_i": F(0),
        "uniform_first": F(1, 3),
    }
    return {
        "manifest": data["manifest"],
        "Q": data["Q"],
        "cases": {name: trial(s, data["words"]) for name, s in cases.items()},
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
