"""Check the detector distinction without the archived sphere mount."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import isclose, log
from pathlib import Path

HERE = Path(__file__).resolve().parent


def test_receiver_entropy_by_finite_differences():
    report = json.loads((HERE / "renewal-57.json").read_text())

    def load(n):
        return 0 if n == 0 else 2 if n == 6 else 1

    words = [
        (k, b, c) for k, b, c in product(range(3), range(7), range(7)) if k or b == 0
    ]
    B = [64, 0, 0, 0, -64, 68, -68]
    C = [97, 0, 0, 0, -97, 101, -101]

    def measures(t):
        sharp, mask = Counter(), Counter()
        for k, b, c in words:
            w = (1 + t * B[b]) * (1 + t * C[c])
            sharp[k, load(b), load(c)] += w
            mask[k] += w

        def entropy(count):
            n = sum(count.values())
            return -sum((p / n) * log(p / n) for p in count.values())

        return mask[0] / sum(mask.values()), entropy(mask), entropy(sharp)

    dx, dm, ds = [a - b for a, b in zip(measures(1e-7), measures(-1e-7), strict=True)]
    outputs = report["readings_at_first_changed_version"]["4"]
    for val, name in ((dm, "routes"), (ds, "sharp_journal")):
        coefs = outputs[name]["log_coefficients"]["calibrated"]
        target = sum(float(Q(v)) * log(int(p)) for p, v in coefs.items())
        assert isclose(val / dx, target, rel_tol=1e-7)
    assert outputs["sharp_journal"]["log_coefficients"]["compensated"] == {}
    assert report["channels"]["reread"] == outputs["sharp_journal"]


def test_survey_and_held_controls():
    raw = (HERE / "renewal-57.json").read_bytes()
    checks = json.loads((HERE / "selector-57.json").read_text())
    assert sha256(raw).hexdigest() == checks["receiver_receipt_sha256"]
    for key in ("balanced", "held", "asymmetric"):
        result = checks[key]
        assert (
            result["signed_refinements"] == 5 * 21147**2
            and result["surviving_refinements"] == 1
        )
        assert result["x_without_thinning"] != result["x_with_thinning"]
        for mask in result["masks"]:
            assert Q(mask["majority_after"]) > Q(mask["majority_before"]) > Q(1, 2)
            assert mask["minimum_conditional_loss_nats"] > 0
            assert Q(mask["regional_work_delta"]) < 0
    for i, weight in enumerate([1 / 15, 7 / 15, 7 / 15]):
        assert (
            weight * checks["balanced"]["masks"][i]["minimum_conditional_loss_nats"]
            > 0.00427
        )
