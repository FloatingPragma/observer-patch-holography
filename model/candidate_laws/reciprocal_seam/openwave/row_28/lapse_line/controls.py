"""Retrospective clock interventions. Reuse the measured four-port trigger records."""

from hashlib import sha256
from itertools import permutations
import json
from math import acosh, log
from pathlib import Path

import numpy as np

from .read import OUT, WAIT, hand, first, held, infer, report, require

HERE = Path(__file__).resolve().parent
QUARTET = "RBAL"


def samples(rows, home, remote, rng):
    def draw(start, end, rate):
        panel = hand.hand_counts(
            start, end, rate, rng.uniform(-3, 3), hand.CHECKPOINTS, rng
        )
        return panel["moved_and_quarter_turned"]

    report(rows)
    a, b = rows["forward0"], rows["forward" + str(WAIT)]
    t = first(b["call"])
    return {
        "prompt_home": draw(0, first(a["reply"]), home),
        "waited_home": draw(0, first(b["reply"]), home),
        "remote_wait": draw(t, t + WAIT, remote),
    }


def assay(pairs, damaged):
    # Matched seed on both arms. Rates are private to acquisition.
    rng = np.random.default_rng(281213)
    rates = dict(R=4 / 5, B=1, A=4 / 5, L=1 / 2 if damaged else 8 / 17)
    panels = {
        i + j: samples(pairs[i + j], rates[i], rates[j], rng)
        for i, j in permutations(QUARTET, 2)
    }
    f, d = infer(panels, QUARTET)
    digest = sha256(json.dumps(panels, separators=(",", ":")).encode()).hexdigest()
    for (i, j), (lo, hi) in d.items():
        require(lo <= abs(QUARTET.index(i) - QUARTET.index(j)) <= hi, "Range transfer")
    c1, p1 = held(f["R"][0], f["A"][0])
    c2, p2 = held(f["R"][1], f["A"][1])
    require(1 < c1 < 1.25 < c2 and acosh(c1) <= log(2) <= acosh(c2), "Positive control")
    require((f["L"][1] < p1) == damaged, "Held rejection")
    require(
        damaged or max(f["L"][0], p1) <= 17 / 8 <= min(f["L"][1], p2), "Held reading"
    )
    return {
        "bare_counts_sha256": digest,
        "rate_times_gap": hand.outward((acosh(c1), acosh(c2))),
        "forecast_F_L": hand.outward((p1, p2)),
        "read_F_L": hand.outward(f["L"]),
    }


def run():
    pairs = json.loads(OUT.read_bytes())["pairs"]
    return {"line": assay(pairs, False), "clock_change": assay(pairs, True)}


if __name__ == "__main__":
    result = json.dumps(run(), indent=2) + "\n"
    require((HERE / "controls.json").read_text() == result, "Control drift")
    print(result)
