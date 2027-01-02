"""A second comparison for the pilot. See AXIS_REPORT_PLAN.md."""

from bz2 import compress, decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_pilot_report.py"))
FILE = HERE / "axis_report.json.bz2"
PLAN = "988ac75a03efb157505ffd2289d05dcb99dcad79fa500eb1d3c35f9aca5b9892"
X, Y = 3070, 2899
TAIL = A["TAIL"][7:]
LEFT = [
    X,
    2897,
    3066,
    3245,
    3424,
    3613,
    3804,
    3611,
    3802,
    3615,
    3808,
    3619,
    3812,
    3627,
    3820,
    3631,
    3824,
    3639,
    3832,
    3643,
    3836,
    4035,
    4238,
    4447,
] + TAIL
RIGHT = [
    Y,
    3072,
    3251,
    3434,
    3623,
    3814,
    4013,
    4212,
    4421,
    4630,
    4417,
    4628,
    4415,
    4626,
    4413,
    4624,
    4411,
    4622,
    4419,
    4632,
    4423,
    4636,
    4431,
    4644,
    4435,
    4648,
    4443,
    4656,
    4447,
] + TAIL
ROUTES = [[], LEFT, RIGHT, [X] + RIGHT, [Y] + LEFT]
PANEL = (4230, 3633, 1350)


def settings(h):
    for j in (4, 6, 8, 10):
        for r in range(len(ROUTES)):
            yield j, r


def exposure(source, back, j, r):
    from continuation import reserve, advance_reserved

    path = ROUTES[r]
    program = A["S"]["Z"]["CASES"][j].copy()
    launch = [A["K"]] * 216 + [2893]
    budget = launch + [u for u, _, n in program for _ in range(n)] + path[:-1] * 3
    t = reserve(source, budget)
    start = source.credit + source.debit
    advance_reserved(t, launch, limit=0, reverse=back)
    pending = [(u, v, n, 0) for u, v, n in program]
    if path:
        pending.append((path[0], None, 3, 128))
        pending.extend((u, v, 3, 128) for v, u in pairwise(path[:-1]))
    cuts = []
    while pending:
        assert not t.settled, (j, r, pending)
        advance_reserved(t, limit=1, reverse=back)
        for trigger in pending.copy():
            u, v, n, bit = trigger
            if start[u] == t.credit[u] + t.debit[u]:
                continue
            w = t.words(u)[start[u] :].tobytes()
            if any(
                k % 8 >= 3
                and k & bit == bit
                and (v is None or t.priority[u, k % 8 - 3] == v)
                for k in w
            ):
                advance_reserved(t, [u] * n, limit=0, reverse=back)
                cuts.append([u, len(w), n])
                pending.remove(trigger)
    advance_reserved(t, reverse=back)
    assert t.settled and not t.remaining
    return cuts, A["Q"]["suffix"](t, start)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates an absent archive.")
    assert sha256((HERE / "AXIS_REPORT_PLAN.md").read_bytes()).hexdigest() == PLAN
    raw = json.dumps(
        A["acquire"](PANEL, settings, exposure), separators=(",", ":")
    ).encode()
    print(len(raw), sha256(raw).hexdigest())
    if sys.argv[1:]:
        with FILE.open("xb") as out:
            out.write(compress(raw))
    assert decompress(FILE.read_bytes()) == raw
