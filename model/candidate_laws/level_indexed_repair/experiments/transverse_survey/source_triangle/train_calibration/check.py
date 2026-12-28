"""Intersect the 43/95 one-tick train calibration with the transverse echo constraints."""

import argparse
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
EXP = HERE.parents[2]
CUT = EXP / "cut_variance"
sys.path.insert(0, str(CUT / "entropy_volume/material_probe"))
from read_probe import MASKS, after_source, book, load, transfers  # noqa: E402

sys.path.insert(0, str(HERE.parent))
from calibrate import equations  # noqa: E402


def bounds(a, b):
    # The issue at an emitter may fall anywhere in its one-credit window.
    # With 43's unit fixed, q is the duration of 95's credit.
    earlier = [(x, y) for x in a for y in b if x[3] < y[3]]
    later = [(x, y) for x in a for y in b if x[3] > y[3]]
    lo = Fraction(0)
    hi = None
    for x, y in earlier:
        for t, u in later:
            # A common relative origin/delivery offset exists iff every lower
            # bound x-q(y+1) is smaller than every upper bound (t+1)-q*u.
            slope = u[2] - y[2] - 1
            bound = t[2] + 1 - x[2]
            if slope > 0:
                q = Fraction(bound, slope)
                hi = q if hi is None else min(q, hi)
            elif slope < 0:
                lo = max(lo, Fraction(bound, slope))
            else:
                assert bound > 0
    assert hi is None or hi > lo
    return lo, hi


def check():
    survey = load(HERE.parent / "surveys.json.gz")
    echoes = load(HERE.parent / "readings.json.gz")
    report = {}
    prior = json.loads(
        (EXP / "source_cone_geometry/crossed_clocks/crossed-clocks.json").read_bytes()
    )
    for seed in (1500, 1501):
        report[str(seed)] = rows = {}
        raw = load(
            (CUT if seed == 1500 else CUT / "nested_sources")
            / f"books-202-{seed}.json.gz"
        )
        sites = {int(h): r for h, r in raw["sites"].items()}
        for m in MASKS:
            k = str(m)
            state = after_source(
                sites, book(raw["modes"]["location"]["runs"][k]["words"])
            )
            original = prior[str(seed)]["arms"][k]["paidTrainsReceivedAt66"]
            data = book(survey[str(seed)][k]["43-66-95"]["3"]["words"])
            gate = transfers(data, state, 45, 66)[7]
            assert gate == original["45"][7]
            prefix = []
            for h in (43, 95):
                observed = [r for r in transfers(data, state, h, 66) if r[3] <= gate[3]]
                assert observed == [r for r in original[str(h)] if r[3] <= gate[3]]
                prefix.append(observed)
            # Every branch records 45 and 66, and records both clocks at
            # whichever radial or transverse endpoint it uses. Check the
            # complete common prefix available locally on every branch.
            for doses in survey[str(seed)][k].values():
                for trial in doses.values():
                    words = book(trial["words"])
                    assert transfers(words, state, 45, 66)[7] == gate
                    for h, expected_train in zip((43, 95), prefix):
                        if h in words:
                            assert [
                                r
                                for r in transfers(words, state, h, 66)
                                if r[3] <= gate[3]
                            ] == expected_train
            p = bounds(*prefix)
            f = bounds(original["43"], original["95"])
            # One tick of uncertainty in the first and last event at each
            # clock gives Δe−1 ≤ s66(Δr+1) on each stationary 43→66 lane.
            r_min, first, last = max(
                (Fraction(y[2] - x[2] - 1, y[4] - x[4] + 1), x, y)
                for x, y in combinations(prefix[0], 2)
            )
            eq = equations(echoes[str(seed)][k]["arms"])["spokes 3"]
            assert eq[3:] == (0, 0, 0) and eq[1] < 0 and eq[2] <= 0
            deficit = -(eq[0] + eq[1] * p[0] + eq[2] * r_min)
            assert deficit > 0
            assert not (p[0] <= Fraction(1, 2) <= p[1])
            rows[k] = dict(
                preGateCounts=list(map(len, prefix)),
                rankEight=gate,
                preGateRate95=list(map(str, p)),
                fullOldTrainRate95=list(map(str, f)),
                lowerRate66=str(r_min),
                witness43to66=[first, last],
                fundedSpokeCoefficients=eq[:3],
                minimumSpokeMismatch=str(deficit),
                minimumUniformErrorPerCorrectedSpan=str(deficit / 3),
            )
            print(
                seed,
                k,
                "prefix",
                p,
                "66 lower",
                r_min,
                "minimum composition error",
                deficit,
            )
    return report


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = json.dumps(check(), sort_keys=True, indent=2) + "\n"
    target = HERE / "bounds.json"
    if args.record:
        target.write_text(data)
    else:
        assert target.read_text() == data
