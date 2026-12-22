"""Fresh detector reading of the first sky-selected blue-offset example."""

import argparse
import json
import math
import numpy as np
from measure import collection, contrasts, rates
from predict import HERE, digest, gains, hand, record


def run():
    path = HERE / "common-stretch-sky.json"
    comparison = json.loads(path.read_text())
    level = next(p for p in comparison["populations"] if p["level"] == 6)
    e = level["sky"]["both_conditional_paths"][0]
    rng = np.random.default_rng(20261129013)
    bank = 2**46
    panels = []
    for sector in (0, 1):
        h = hand(e["source_port"], sector)
        gs = gains(
            e["source_port"], e["receiver_port"], e["cell"] < e["peer"], sector, False
        )
        local = collection(h, e["p_source"], gs, False, rng, bank_size=bank)
        terminal = collection(h, e["p_receiver"], gs, True, rng, bank_size=bank)
        result = contrasts(rates(local, bank), rates(terminal, bank))
        assert result["s_99"][0] <= e["line_scales"][sector] - 1 <= result["s_99"][1]
        assert result["Q_99"][0] <= e["Q"][sector] <= result["Q_99"][1]
        panels.append(
            dict(triplet=sector, reading=result, local=local, terminal=terminal)
        )
    a, b = [p["reading"] for p in panels]
    mismatch = math.log1p(a["s"]) - math.log1p(b["s"])
    bounds = [
        math.log1p(a["s_99"][0]) - math.log1p(b["s_99"][1]),
        math.log1p(a["s_99"][1]) - math.log1p(b["s_99"][0]),
    ]
    assert bounds[0] > 0 and all(p["reading"]["Q_99"][1] < 1 for p in panels)
    return dict(
        selection="first joint case in the post-sky fixed-multiplier census",
        source_sha256=digest(path),
        setup=e,
        simulated_trials_per_count=bank,
        panels=panels,
        log_line_disagreement=mismatch,
        log_disagreement_99=bounds,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    record("selected-offset.json", run(), cli.parse_args().write)
    print(
        "Verified a small intrinsic blueshift and its two-line disagreement on the first post-fit example."
    )
