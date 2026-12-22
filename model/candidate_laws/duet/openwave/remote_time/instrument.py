"""Local predictive instrument in measured path coordinates."""

from flint import arb
from .inversion import identity
from .reader import SOURCE, arms


def recover(model, d, q):
    """Recover wait, approval and both-approved load updates, marginal over senses."""
    start, trace, x, y, j, s = model
    ident = identity(9)
    w = 2 * d * q
    ordinary = x.inv() * w
    held = s * j.inv() * s * w
    turns = {}
    diff = 0 * ident
    for k, Y in y.items():
        term = (Y.inv() * w - ordinary - (s - ident) * w) * (1 / (q / d - 1))
        turns[k] = d * s - term * (1 / (26 * d))
        diff += term
    idle = ident - (ordinary - diff - ident * (3 * w)) * (arb(1) / 165)
    onsite = ident - (held - diff * (q / d) - s * (3 * w)) * (arb(1) / 165)
    return dict(
        turns=turns,
        empty=d * s,
        holding=q * s,
        wait=idle - d * s,
        wait_holding=onsite - q * s,
        start=start,
        trace=trace,
        d=d,
        q=q,
    )


def likelihood(detector, holder, word):
    """Probability conditional on specified pair offers. A step is
    (kind, first, second, first approves, second approves). For a reserve
    question the first home is the donor. Average over both load settings.
    """
    col = detector["start"]
    d, q = detector["d"], detector["q"]
    for kind, i, j, u, v in word:
        if j not in arms(i) or kind not in ("load", "reserve"):
            raise ValueError("A reported pair offer is required")
        for a, b, yes in ((i, j, u), (j, i, v)):
            if a != SOURCE:
                prob = q if a == holder else d
                col = col * (prob if yes else 1 - prob)
            elif not yes:
                col = detector["wait_holding" if a == holder else "wait"] * col
            elif kind == "load" and u and v:
                col = (detector["turns"][b] * col) * (q / d if a == holder else 1)
            else:
                col = detector["holding" if a == holder else "empty"] * col
        if kind == "reserve" and u and v and holder == i:
            holder = j
    return (detector["trace"] * col)[0, 0]
