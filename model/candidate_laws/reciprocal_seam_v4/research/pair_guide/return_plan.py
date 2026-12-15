"""Four settings for coherent reversal without reading which stock was emitted."""

from ..open_guide.return_clock import OFFSETS

SETTINGS = ((0, 0), (1, 0), (0, 1), (1, 1))
DELAYS = 96
TRIALS = 2**27
SEED = 1249
CASES = ("ordinary", "even", "odd", "active", "joint")


def contrast(lines, weights):
    lower, upper = 0., 0.
    for (a, b), w in zip(lines, weights, strict=True):
        lower += min(w*a, w*b)
        upper += max(w*a, w*b)
    return lower, upper


def signals(lines):
    return dict(parked=lines[0], left=contrast(lines, (-1, 1, 0, 0)),
                right=contrast(lines, (-1, 0, 1, 0)),
                interaction=contrast(lines, (1, -1, -1, 1)))


def predict(account):
    rows = []
    for r in account["rows"]:
        if r["load"] != 0:
            continue
        a, b = [v["rest"] for v in r["arms"]]
        together = contrast([a, b], (1, 1))
        rows.append(dict(even=r["even"], parked=r["fee"], left=a, right=b,
                         both=together, interaction=(0., 0.)))
    return rows
