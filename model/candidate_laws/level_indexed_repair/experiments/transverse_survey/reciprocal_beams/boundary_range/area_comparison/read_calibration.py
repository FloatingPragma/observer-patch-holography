"""Pair the measured parity source with the area cap on its mounted echo histories."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_serial import after_source, book, incidence, run, source_prefix  # noqa: E402


from disjoint_cuts import A, B  # noqa: E402


def check():
    echo = run()
    assert json.loads(json.dumps(echo)) == json.loads(
        (HERE / "serial-readings.json").read_text()
    )
    bounds = {}
    for label in ("finiteAreaUpperBoundInSquaredLightCredits", "stationaryRepeatLimit"):
        cap = Q(echo[label])
        bounds[label] = str(1 / (2 * cap))
    assert list(bounds.values()) == ["4096/1089", "4"]
    distribution = {}
    for seed in (1501, 1502):
        source, cold = source_prefix(seed)
        probabilities = Counter()
        derivatives = Counter()
        masks = {"even": [], "odd": []}
        for m in range(16):
            words = book(source[str(m)]["words"])
            rows, _, _, sent, got, _, _ = incidence(cold, words)
            assert got.keys() <= sent.keys()
            # The four source grants eventually reach the absorbing boundary.
            # Every payment incident to either measured region has two ends.
            unmatched = sent.keys() - got.keys()
            assert len(unmatched) == 4
            for home, door, _ in unmatched:
                target = cold[home]["near"][door]
                assert home not in A | B and target not in cold
            assert all(
                cold[t[0]]["near"][t[1]] == rows[idx][0] for t, idx in got.items()
            )
            cuts = tuple(
                sum(
                    int(ticket[0] in region) - int(rows[idx][0] in region)
                    for ticket, idx in got.items()
                )
                for region in (A, B)
            )
            sites = after_source(cold, words)
            bits = [sites[h]["debit"] - sites[h]["credit"] - 3 for h in (4, 6, 0, 2)]
            assert set(bits) <= {0, 1}
            xy = sum(bits[:2]), sum(bits[2:])
            assert xy == cuts
            sign = (-1) ** sum(xy)
            masks["even" if sign == 1 else "odd"].append(m)
            probabilities[xy] += (1 + Q(1, 2) * sign) / 16
            derivatives[xy] += Q(sign, 16)
        assert all(len(group) == 8 for group in masks.values())
        for (x, y), weight in probabilities.items():
            px = sum(v for (a, _), v in probabilities.items() if a == x)
            py = sum(v for (_, b), v in probabilities.items() if b == y)
            assert weight / (px * py) == (Q(3, 2) if (x + y) % 2 == 0 else Q(1, 2))
        assert sum(v for (x, y), v in derivatives.items() if (x + y) % 2 == 0) == Q(
            1, 2
        )
        assert sum(derivatives.values()) == 0
        distribution[str(seed)] = masks
    return dict(
        sourceParityBeforeEchoPriming=distribution,
        returnedEchoes=echo["earlyTrueEchoes"],
        areaPerSquaredLightCredit={k: echo[k] for k in bounds},
        calibrationFloorInUnitsOfLn3=bounds,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(check(), indent=2) + "\n"
    path = HERE / "calibration-readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print("Source groups and serial echo caps paired on all 32 preparations.")
