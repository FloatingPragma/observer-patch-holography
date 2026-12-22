"""Integrate the discrete score with input masses. No fitting to the outputs."""

from itertools import product
import json
from math import fsum
from statistics import NormalDist

import numpy as np

from . import partition_run as trials, read

check = read.check
NORMAL = NormalDist()
ARM = ("reference", "matched", "angle")


def mass(m, gate, u, v):
    # Integrate the raw independent draws with no reference to the answers.
    a, b = read.stat(m, 0), read.stat(m, 1)
    p = (1 - b["q"], b["q"] - a["q"], a["q"])
    hi, lo = NORMAL.cdf(-b["width"]), NORMAL.cdf(-a["width"])
    r = (lo, hi - lo, 1 - hi)
    return p[gate] * r[u] * r[v] / 2


def predicted(gate, u, v, coin, arm):
    entered = gate == 2 or (gate == 1 and arm != 0)
    if not entered:
        return 2 * coin - 1
    level = 2 if arm == 1 else 1
    return 1 if (u >= level) == (v >= level) else -1


def report(view=trials.VIEW):
    observed = {}
    audits = []
    writes = 0
    for key, config, p in read.packets(view, trials):
        m, h, g, u, v, f, arm = config
        local = read.decode(p, 0)
        check(
            local["score"] == predicted(g, u, v, f, arm),
            "score differs within interval",
        )
        if arm == 0:
            common = p["lo"] + p["hi"]
            magnitudes = abs(p["lo"] - p["hi"])
        else:
            # At a new write the centres can change. Only the raw
            # differences are shared then, not generally the means.
            np.testing.assert_allclose(
                (p["lo"] + p["hi"])[0], common[0], rtol=0, atol=1e-12
            )
            np.testing.assert_allclose(
                abs(p["lo"] - p["hi"]), magnitudes, rtol=0, atol=1e-12
            )
        observed[config] = local["score"]
        writes += len(p["word"])
        audits.append([int(key), local["zero"], local["other"], local["score"]])
    groups = []
    for m, h in product(range(2), (-1, 1)):
        runs = {}
        for arm, label in enumerate(ARM):
            values = [
                (mass(m, g, u, v), s)
                for (n, b, g, u, v, f, a), s in observed.items()
                if (n, b, a) == (m, h, arm)
            ]
            check(
                len(values) == 54 and abs(fsum(w for w, s in values) - 1) < 1e-14,
                "weight",
            )
            weighted = fsum(w * s for w, s in values)
            expected = read.stat(m, arm)["b"]
            check(abs(weighted - expected) < 1e-11, "calibration")
            runs[label] = dict(
                positive=sum(s == 1 for w, s in values),
                observed=weighted,
                expected=expected,
                error=weighted - expected,
                unweighted=fsum(s for w, s in values) / 54,
            )
        diffs = {}
        for name in ("matched", "angle"):
            y = runs[name]["observed"] - runs["reference"]["observed"]
            y0 = runs[name]["expected"] - runs["reference"]["expected"]
            check(abs(y - y0) < 1e-11, "unresolved change")
            diffs[name] = dict(
                change=y,
                expected=y0,
                error=y - y0,
                representative_changes=sum(
                    observed[t] != observed[(*t[:-1], 0)]
                    for t in observed
                    if t[:2] == (m, h) and t[-1] == ARM.index(name)
                ),
            )
        groups.append(dict(size=m, polarity=h, arms=runs, differences=diffs))
    return dict(
        n=len(observed),
        writes=writes,
        groups=groups,
        columns=["index", "local0", "local294", "score"],
        comparisons=audits,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
