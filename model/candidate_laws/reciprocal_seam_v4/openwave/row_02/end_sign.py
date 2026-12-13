"""Use one sharp endpoint return to distinguish the five folds and both signs."""

from hashlib import sha256
import json
from math import cos
from pathlib import Path

from . import alias_transfer as a
from . import guide, staggered


def endpoint(p, g, beta, magnitude, sign):
    angle = g + 1.5 * sign * (beta + magnitude)
    stay = 1 - p
    return stay**2 + p**2 * stay - 2 * p * stay**1.5 * cos(angle)


def predict(crossing, branch, sign):
    """Enclose every compatible endpoint probability on the whole rectangle."""
    bounds = (crossing, branch["g"], branch["beta"], branch["D"])
    p, g, beta, magnitude = (sum(x) / 2 for x in bounds)
    dp, dg, db, dd = ((y - x) / 2 for x, y in bounds)
    value = endpoint(p, g, beta, magnitude, sign)
    error = 10 * dp + 2 * dg + 3 * (db + dd) + 1e-10
    return [max(0.0, value - error), min(1.0, value + error)]


def infer(first, second, end):
    panel = a.candidates(first, second)
    matches = []
    for i, branch in enumerate(panel["aliases"]):
        for sign, name in ((-1, "negative"), (1, "positive")):
            interval = predict(panel["crossing"], branch, sign)
            branch[name] = interval
            if guide.compatible(interval, end):
                matches.append((i, sign))
    if len(matches) != 1:
        raise ValueError("The endpoint does not identify a unique signed branch")
    i, sign = matches[0]
    return dict(
        **panel,
        end_observed=list(guide.bounds(end)),
        selected=i,
        sign=sign,
        chi=sorted(sign * d / 3 for d in panel["aliases"][i]["D"]),
    )


def read(mounted=False):
    raw = Path(staggered.__file__).with_suffix(".json").read_bytes()
    src = json.loads(raw)
    local, _ = staggered.wiring(mounted)
    for k in ("manifest_sha256", "archive_sha256", "release", "seed"):
        assert src[k] == local[k]
    assert src["path"] == list(staggered.PATH) and src["origin"] == 40
    assert src["stops"][:2] == [1, 2] and src["local_counts_per_sweep"] == 6
    assert src["trials"] == guide.TRIALS
    bank = src["panels"]["-1"]
    records = bank["home"][:2] + [bank["end_return_2"]]
    return dict(
        release=src["release"],
        manifest_sha256=src["manifest_sha256"],
        staggered_sha256=sha256(raw).hexdigest(),
        observers=[40, 40, 0],
        counts=[6, 12, 12],
        records=records,
        frequency_error=guide.RADIUS,
        **infer(*records),
    )


if __name__ == "__main__":
    guide.cli(read, __file__)
