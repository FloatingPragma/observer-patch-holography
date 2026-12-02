"""Test the deposited one-turn counts against native pointer probabilities and two alternatives."""

from hashlib import sha256
from itertools import product
import json
from math import sqrt

from scipy.stats import binom

from model.experiments.joined_seam.replay import charged_write
from .probe import HERE, STAGED, TRIALS, calibrated_turns, exact_reduction, require


COUNT_SHA256 = "93173218207afb03f74e02d131f544877eff0c14efbe51a37566366870bfec16"
LABELS = ["plus_clean", "plus_failed", "minus_clean", "minus_failed"]
FAMILY = 6 * 24 * 2 * 4 + 2 * 24 * 2


def audit(record):
    require(record["earlier_staged_receipt_sha256"] == sha256(STAGED.read_bytes()).hexdigest()
            and record["draws_per_joint_setting"] == TRIALS and record["joint_count_order"] == LABELS,
            "Source, count denominator or outcome labels differ")
    exact_reduction(charged_write, parked=False)
    turns, _, _ = calibrated_turns()
    panels = product(("native_stage", "native_after_return", "parked_stage"),
                     ("upper_neutral", "lower_charged"))
    tests = {"native": [], "parked": [], "sharp_half_scalar": []}
    for (cut, source), panel in zip(panels, record["conditions"], strict=True):
        require([cut, source] == [panel["cut"], panel["source"]], "Unmatched stored cohort")
        failed = 0
        for k, (turn, counts) in enumerate(zip(turns, panel["pulse_counts"], strict=True)):
            sign = (-1)**(k % 2)
            require((counts["port"], counts["turn_sign"]) == (k//2, sign), "Unmatched port word")
            code = int(source == "lower_charged")
            # M=(I+U)/2 on the blank collar; unitarity gives ||Ms||² = Re <s|M|s>.
            overlap = (1 + turn[code, code])/2 if cut == "native_stage" else 1
            clean = overlap.real
            for axis, fringe in (("X", clean), ("Y", overlap.imag)):
                hits = counts[axis]
                require(len(hits) == 4 and all(type(n) is int and n >= 0 for n in hits)
                        and sum(hits) == TRIALS, "Incomplete signed and blank-return counts")
                failed += hits[1] + hits[3]
                probabilities = [(1+clean+2*fringe)/4, (1-clean)/4,
                                 (1+clean-2*fringe)/4, (1-clean)/4]
                require(abs(sum(probabilities)-1) < 1e-14, "Incomplete native outcome law")
                word = f"{cut}/{source}/port{k//2}/{sign:+d}/{axis}"
                for label, h, p in zip(LABELS, hits, probabilities, strict=True):
                    tests["native"].append((word+"/"+label, h, p))
                if cut == "native_stage" and source == "lower_charged":
                    plus = hits[0] + hits[1]
                    tests["parked"].append((word, plus, 1 if axis == "X" else 0.5))
                    # The scalar calibrator has sin(phi)=-1/4 at the positive port command.
                    cosine, sine = sqrt(15)/4, -sign/4
                    tests["sharp_half_scalar"].append((word, plus, (1+(cosine if axis=="X" else sine))/2))
        require(failed == panel["failed_blank"] and panel["total_pointers"] == 48*TRIALS,
                "Unbalanced stored blank-return totals")

    require(sum(map(len, tests.values())) == FAMILY, "Multiplicity family differs")
    result = {}
    for law, rows in tests.items():
        worst = (2., "")
        rejected = []
        for word, hits, p in rows:
            require(0 <= p <= 1, "Invalid native or control probability")
            tail = min(1., 2*min(binom.cdf(hits, TRIALS, p), binom.sf(hits-1, TRIALS, p)))
            if tail < worst[0]:
                worst = (float(tail), word)
            if tail < 0.01/FAMILY:
                rejected.append(word)
        result[law] = {"bins": len(rows), "least_two_sided_tail": worst[0],
                       "least_tail_setting": worst[1], "rejected_settings": rejected}
    return {"receipt_sha256": COUNT_SHA256, "shots_per_setting": TRIALS,
            "family_size": FAMILY, "family_error": 0.01, "tests": result}


if __name__ == "__main__":
    raw = (HERE / "results.json").read_bytes()
    require(sha256(raw).hexdigest() == COUNT_SHA256, "The historical one-turn count file differs")
    result = audit(json.loads(raw))
    print(json.dumps(result, indent=2))
    require(not result["tests"]["native"]["rejected_settings"], "Archived counts reject a native bin")
    require(all(result["tests"][law]["rejected_settings"] for law in ("parked", "sharp_half_scalar")),
            "An alternative survived this pointer family")
