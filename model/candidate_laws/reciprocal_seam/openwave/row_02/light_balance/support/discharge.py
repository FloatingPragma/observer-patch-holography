"""Bound how much energy could leave a quiet source on the closed support aperture."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from math import lcm
import sys

import sympy as sp

from .....electric import CHARGE_THIRDS, repair_terms, swap_term
from .measure import A, H, HERE, OUT, l

RESULT = HERE / "discharge.json"


def inventory():
    checked = 0
    for a, b in product(range(7), repeat=2):
        for t in (*repair_terms(a, b), swap_term(a, b)):
            q, r = CHARGE_THIRDS[a], CHARGE_THIRDS[b]
            assert sorted((q, r)) == sorted((q + t.flux, r - t.flux))
            assert q + t.flux == CHARGE_THIRDS[t.left]
            assert r - t.flux == CHARGE_THIRDS[t.right]
            checked += 1
    return checked


def survey(chart, quiet):
    # Ground one potential. On the other n-1 owners the inverse of the
    # grounded Laplacian prices every assignment, including charge at ground.
    sites = sorted(set(sum(chart["faces"], [])))
    edges = [(x, y) for x, y, _ in chart["links"]]
    d = sp.Matrix([[int(x == i) - int(x == j) for i, j in edges] for x in sites[:-1]])
    inverse = (d * d.T).inv()
    scale = lcm(*(int(v.q) for v in inverse))
    g = [[int(v * scale) for v in r] + [0] for r in inverse.tolist()]
    g.append([0] * len(sites))
    allowed = [i for i, x in enumerate(sites) if x not in quiet]
    threshold = Q(chart["chosen"]["blank"]) * 36 * scale
    best = None
    inside = total = 0
    for minus in combinations(allowed, 2):
        rest = [x for x in allowed if x not in minus]
        a, b = minus
        fixed = 9 * (g[a][a] + g[b][b] + 2 * g[a][b])
        linear = [g[t][t] - 6 * (g[t][a] + g[t][b]) for t in range(len(sites))]
        for plus in combinations(rest, 6):
            value = fixed + sum(linear[t] for t in plus)
            value += 2 * sum(g[i][j] for i, j in combinations(plus, 2))
            total += 1
            inside += value <= threshold
            if best is None or value < best:
                best = value
                witness = dict(
                    negative=[sites[i] for i in minus],
                    positive=[sites[i] for i in plus],
                )
    floor = Q(best, 36 * scale)
    return dict(
        zero_cuts=quiet,
        assignments=total,
        at_or_below_blank=inside,
        minimum=str(floor),
        witness=witness,
        available_above_minimum=str(Q(chart["work"]) - floor),
    )


def measure():
    raw = OUT.read_bytes()
    data = json.loads(raw)
    assert data["manifest_sha256"] == l.MANIFEST and data["lead"] == 79044661257994
    chart, expanded = data["charts"][:2]
    assert len(chart["links"]) == 15 and len(expanded["links"]) == 19
    assert [H, 1553752691] == [expanded["faces"][-1][i] for i in (0, -1)]
    assert data["meter"]["static"][:2] == [
        [c["work"], c["chosen"]["blank"], c["chosen"]["excess"]]
        for c in (chart, expanded)
    ]
    cuts = {i: Q(0) for i in sum(chart["faces"], [])}
    for x, y, f in chart["links"]:
        cuts[x] += Q(f)
        cuts[y] -= Q(f)
    assert sorted(cuts.values()) == [-3] * 2 + [0] * 5 + [1] * 6
    assert (cuts[A], cuts[H]) == (-3, 0)
    # Exterior enlargement is a detector control. All new owners start vacant.
    assert len(cuts) == 13 and expanded["faces"][:3] == chart["faces"]
    panels = {
        key: survey(chart, quiet)
        for key, quiet in [
            ("any", []),
            ("source", [A]),
            ("partner", [H]),
            ("both", [A, H]),
            ("group_and_partner", [A, H, *data["supports"]]),
        ]
    }
    low = Q(panels["partner"]["minimum"])
    high = Q(panels["both"]["minimum"])
    limit = Q(chart["chosen"]["blank"])
    assert low < limit < high
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=l.MANIFEST,
        lead=data["lead"],
        receipts_sha256=sha256(raw).hexdigest(),
        scope="Closed, balanced endpoint tests in the field work units of the support comparison.",
        terms=inventory(),
        initial=chart["work"],
        leave=chart["chosen"]["excess"],
        residual_limit=str(limit),
        panels=panels,
        mean_clear_fraction_upper=str((limit - low) / (high - low)),
        expanded=dict(
            extra_face=expanded["faces"][-1],
            leave=expanded["chosen"]["excess"],
            residual_limit=expanded["chosen"]["blank"],
            both=survey(expanded, [A, H]),
        ),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Use assertions and optionally --write")
    body = json.dumps(measure(), indent=2) + "\n"
    if "--write" in sys.argv:
        RESULT.write_text(body)
    else:
        assert body == RESULT.read_text()
