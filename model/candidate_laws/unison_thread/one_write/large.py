"""Test a single locked L3 opening and intervention forecast."""

from pathlib import Path
import json
import sys
from . import ordinary as o, mirror, natural_audit, outcomes, remote, scale, settle as s

BOOK = ([(3, 1643001)], s.HERE / "L3_PLAN.md")
KEY = "L3-1643001"


def pin():
    return dict(
        collider=s.run.booking.KERNEL,
        kernel=s.run.KERNEL_HASH,
        plan=s.digest(BOOK[1]),
        source=s.digest(s.HERE / "large.json"),
        selection=s.digest(s.HERE / "chosen.json"),
    )


def setting():
    scores = json.loads((s.HERE / "chosen.json").read_bytes())
    if scores["choice"] != KEY or scores["manifest"] != s.digest(s.HERE / "large.json"):
        raise ValueError("no selection or source mismatch")
    return scores["cases"][KEY]


def report(root, other):
    base = outcomes.manifest(root, "large.json")["cases"][KEY]
    repeat = outcomes.manifest(other, "large-mirror.json")
    score = setting()
    trip = score["selected"]
    if any(repeat[k] != v for k, v in pin().items()) or list(repeat["cases"]) != list(
        mirror.arms((KEY, trip))
    ):
        raise ValueError("wrong comparison")
    readings = {}

    def verify(data):
        info, tape, y = data
        if o.compare(info, tape) != {
            k: score[k] for k in ("selected", "returns", "separated")
        }:
            raise ValueError("different selection")
        readings["trace"] = natural_audit.check(info, tape, y, score)
        readings["scale"] = scale.estimate(info, tape, threshold=100)

    q = outcomes.compare(
        root, other, KEY, trip, base, repeat["cases"], remote.examine, verify
    )
    w = readings["scale"]["radius_floor"] - 1e-8
    lower = 2 * w * trip["chord"]
    r = q["far"]
    at = trip["contacts"][-1][4]
    end = trip["start"] + trip["span"]
    room = end <= r["last_A_compared"]
    prediction = dict(
        round_exceeds=lower > trip["span"],
        same_before=r["first_A_change"] == end
        and all(r["earlier_A_unchanged"].values()),
        singles=room and r["start_home"][-1][at] == 40,
        partner=room and r["lab_A"][-1][at] == trip["moves"][-1][1],
    )
    return dict(
        lower=lower,
        writes=trip["span"],
        prediction=prediction,
        **readings,
        comparisons=q,
    )


if __name__ == "__main__":
    mode = sys.argv[1]
    args = list(map(Path, sys.argv[2:]))
    if mode == "run":
        o.original.generate(*args, BOOK)
    elif mode == "select":
        print(json.dumps(o.selection(*args, book=BOOK), indent=1, allow_nan=False))
    elif mode == "mirror":
        s.repeat.generate(
            *args, mirror.arms((KEY, setting()["selected"])), pin(), task=mirror.one
        )
    elif mode == "read":
        print(json.dumps(report(*args), indent=1, allow_nan=False))
    else:
        raise ValueError("unexpected action")
