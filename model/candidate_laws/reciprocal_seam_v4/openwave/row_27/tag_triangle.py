"""Test reciprocal transport by changing GH and leaving all three endpoints intact."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import prod
from pathlib import Path
from . import live_tags as e

OUT = Path(__file__).with_suffix(".json")
FORWARD = ("CD", "DI", "IC")
REVERSE = tuple(s[::-1] for s in FORWARD)


def first(k, edge, phase=1, randomize=False):
    if edge not in FORWARD + REVERSE or phase not in (-1, 0, 1) or k not in (1, 2, 3):
        raise ValueError("invalid comparison")
    sender, last = edge
    stop = e.trace_front(sender, last, 0, 17)
    need = {last}
    plan = {}
    for n in range(stop, 0, -1):
        drop = set(e.ID[:-1]) - need
        seq = []
        for r in e.LAYERS[(n - 1) % 5]:
            if need.intersection(r):
                need.update(r)
                seq.append(r)
        plan[n] = (seq, "".join(sorted(drop)))
    rho = e.label(e.start(k), sender, True)
    for n in range(1, stop + 1):
        seq, drop = plan[n]
        for r in seq:
            rho = e.gate(rho, r, 0 if randomize else (phase if n == 1 else 1))
        rho = e.clear(rho, drop)
    return stop, e.tr(e.hit(rho, last)) * 3 / 2


def cycle(q):
    return prod(q[s] for s in FORWARD) / prod(q[s] for s in REVERSE)


def from_source(p):
    d = p - F(1, 3)
    return (
        4
        * (1 - F(3, 2) * d)
        * (1 + F(45, 64) * d)
        / ((1 + F(27, 16) * d) * (1 + F(9, 32) * d))
    )


def report():
    raw = e.OUT.read_bytes()
    archive = json.loads(e.reg.OUT.read_bytes())
    e.reg.verify(archive)
    assert json.loads(raw)["manifest_sha256"] == e.reg.DIGEST
    rows = []
    for name, h, r in (
        ("native", 1, False),
        ("reversed_first", -1, False),
        ("incoherent_first", 0, False),
        ("incoherent_all", 0, True),
    ):
        samples = []
        for k in (1, 2, 3):
            t, q = {}, {}
            for direction in FORWARD + REVERSE:
                t[direction], q[direction] = first(k, direction, h, r)
            assert min(q.values()) > 0
            if name == "native":
                assert cycle(q) == from_source(F(k, 6))
            samples.append(
                dict(initial_odd=F(k, 6), receiver_mark=t, contrast=q, ratio=cycle(q))
            )
        rows.append(
            dict(
                setting=name,
                readings=samples,
                high_over_low=samples[2]["ratio"] / samples[0]["ratio"],
            )
        )
    return dict(
        scope="First material matches under a fixed schedule. No proper optical distances supplied.",
        manifest_sha256=e.reg.DIGEST,
        tag_receipt_sha256=sha256(raw).hexdigest(),
        trials=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str, allow_nan=False))
