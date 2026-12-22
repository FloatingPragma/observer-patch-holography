"""Two-write endpoint gates. The sphere, interaction and read mask are unchanged."""

from pathlib import Path
import sys
import json
from . import run as r, read

VIEW = r.HERE / "guard_view"
BOOK = {"1781001": (1781001, 1, "guard"), "1781002": (1781002, -1, "guard")}


def pin():
    return dict(**r.pin(), guard=r.s.digest(r.HERE / "GUARD_PLAN.md"))


def report(view=VIEW):
    result = {}
    for key, a, c, n, setting in read.packets(view, BOOK, pin()):
        rows, tail = read.sender(read.inputs(a, 0, c), 11)
        replies = read.responder(read.inputs(a, 1, c))
        moves = read.verify(a, n, c, setting)
        cycles = []
        for i, (y, b) in enumerate(zip(rows, replies, strict=True)):
            start, stop = y["start"], y["stop"]
            hold = b["send"] - b["receive"] - 2
            steps = int(moves[start - 1 : stop].sum())
            read.check(start == (3 if not i else rows[i - 1]["stop"] + 2), "launch")
            read.check(
                not y["retries"] and not b["retries"] and steps == 11, "reflection"
            )
            read.check(
                y["x"] == b["x"] and hold == 10 * (y["x"] != b["k"]), "switch settings"
            )
            outward = b["receive"] - start
            inward = stop - b["send"]
            read.check(0 <= outward <= 7 and 0 <= inward <= 2, "directed travel")
            cycles.append(
                dict(
                    **y,
                    reply=b,
                    steps=steps,
                    adjusted=y["duration"] - hold,
                    outward=outward,
                    inward=inward,
                )
            )
        read.check(
            len(cycles) == 192 and tail is None and c == cycles[-1]["stop"],
            "incomplete",
        )
        result[key] = dict(
            writes=n,
            controlled=c,
            charge=setting[1],
            mode=setting[-1],
            key=read.score([o["guess"] == o["reply"]["k"] for o in cycles]),
            without_request=read.score(
                [(1 if o["duration"] <= 11 else -1) == o["reply"]["k"] for o in cycles]
            ),
            timing={
                k: read.spread([o[k] for o in cycles])
                for k in ("duration", "adjusted", "outward", "inward")
            },
            cycles=cycles,
        )
    return result


if __name__ == "__main__":
    if len(sys.argv) > 1:
        r.s.repeat.generate(
            Path(sys.argv[1]), Path(sys.argv[2]), BOOK, pin(), task=r.one
        )
    else:
        print(json.dumps(report(), indent=1))
