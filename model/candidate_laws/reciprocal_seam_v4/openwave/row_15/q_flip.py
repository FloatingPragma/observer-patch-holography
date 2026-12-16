"""Two free AB visits after the Q closure, with every sharp word retained."""

import json
from fractions import Fraction as F
from pathlib import Path

from ..row_26 import q_generator as qg

OUT = Path(__file__).with_suffix(".json")


def endpoints():
    q = qg.q
    _, homes, panel, ids = q.apparatus()
    names = dict(zip(ids, q.NAMES, strict=True))
    result = {}
    edge = homes["A"], homes["B"]
    assert panel.edges[1] == edge
    for i, word in names.items():
        labels = dict(zip(panel.owners, panel.words[i], strict=True))
        e = q.sharp(homes, panel, i, False)
        ab = q.Sector([edge], {v: labels[v] for v in edge}, [panel.fluxes[i][1]])
        j = panel.swaps[1, i]
        after = q.sharp(homes, panel, j, False)
        assert all(e[d] == after[d] for d in e if d not in (edge, edge[::-1]))
        assert ab.fluxes == ((e[edge],), (after[edge],))
        assert e[edge] == -after[edge]
        result[word] = {
            "labels": ab.initial,
            "incident": sorted(
                (a, b, int(v)) for (a, b), v in e.items() if a in edge and v
            ),
            "two_visits": names[j],
        }
    return result


def report():
    data = qg.report()
    rows = endpoints()
    prices = data["words"]
    for word, row in rows.items():
        target = row["two_visits"]
        row["principal_loss"] = [
            prices[word][i] - prices[target][1 - i] for i in (0, 1)
        ]
    slope = data["log_slope"]
    # Each sharp hop misses at most 1%, each end odd rate is within 1e-4 of half.
    loss_max = rows["AC"]["principal_loss"][1]
    residual = 2 * slope[0] - loss_max / 100 - 8 * F(11, 14) / 10000
    return {
        "manifest": data["manifest"],
        "inputs": rows,
        "odd_at_0_1_2": [F(1, 2)] * 3,
        "hop_at_0_1_2": [0, F(1, 2), 1],
        "pooled_principal_loss_difference": slope,
        "AC_minus_AD_principal_loss": [2 * b for b in slope],
        "centred_loss": 0,
        "sharp_max_error_lower_AB_only": slope[0],
        "residual_contrast_lower_at_99pct_odd_error_1e_4": residual,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
