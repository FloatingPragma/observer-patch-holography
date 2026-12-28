"""Test common-incidence capture and ask for a fresh reply after clearance."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
bench = runpy.run_path(str(HERE.parent / "acquire.py"))
sphere, counts, delta = (bench[k] for k in ("sphere", "counts", "delta"))
GUIDES = (
    (32674326, 32674321, 32674416, 32674377, 33360944, 32674382, 32674325),
    (32674318, 32674313, 32674400, 32674407, 32674404, 32674402, 32674317),
)


def question(cold, ids, seed, join, record):
    funding = [ids[seed]] if seed is not None else []
    bank = sphere.reserve(cold, funding)
    before = counts(bank)
    sphere.advance_reserved(bank, funding)
    tape = {}
    for frame in record["frames"]:
        for u, word in frame.items():
            tape[u] = tape.get(u, "") + word
    assert tape == delta(bank, before) and bank.settled
    inquiry = sphere.reserve(bank, [ids[join]])
    sphere.advance_reserved(inquiry, [ids[join]], limit=0)
    frames = []
    while not inquiry.settled:
        old = counts(inquiry)
        inquiry.advance(limit=1)
        if frame := delta(inquiry, old):
            frames.append(frame)
        assert len(frames) < 20
    return frames


def run(width):
    with gzip.open(bench["OLD"] / "books.json.gz") as stream:
        calibration = json.load(stream)
    reporters = calibration["reporters"]
    panels, rosters = [], []
    for priority in (0, 1):
        bare, ids, roster = bench["lab"]["apparatus"](width, priority, False, reporters)
        names = {i: u for u, i in ids.items()}
        for guide in GUIDES:
            t, u, v, n, opposite, same, witness = guide
            sites = set(guide)
            fork = sphere.chart(n)[(sphere.chart(n).index(v) + 1) % 3]
            reply = sphere.chart(fork)[(sphere.chart(fork).index(n) + 1) % 3]
            assert fork in (opposite, same) and reply not in sites
            for z in sites | {reply} | {b for a in sites for b in sphere.chart(a)}:
                sides = list(sphere.chart(z))
                incoming = [names[int(i)] for i in bare.priority[ids[z]] if i >= 0]
                assert set(incoming) == {i for i in sides if not sphere.drain(i // 2)}
                for k, b in enumerate(sides):
                    assert bare.near[ids[z], k] == (
                        bare.a.sink if sphere.drain(b // 2) else ids[b]
                    )
                assert roster.setdefault(str(z), [sides, incoming]) == [sides, incoming]
            arms = []
            for hole in (False, True):
                primary = bench["apparatus"](
                    bare, ids, (opposite, n, v, u, t), sites, witness, hole
                )
                hand = primary.a.hand.copy()
                hand[ids[same]] = sphere.chart(same).index(n)
                cold = sphere.Settlement(replace(primary.a, hand=hand)).advance()
                assert cold.settled and not counts(cold).any()
                for source in (None, opposite, same):
                    record = bench["acquisition"](cold, ids, source, reporters, sites)
                    inquiry = question(cold, ids, source, n, record)
                    arms.append(
                        dict(hole=hole, source=source, inquiry=inquiry, **record)
                    )
            panels.append(dict(priority=priority, guide=guide, arms=arms))
        rosters.append(roster)
    return dict(
        support=calibration["support"],
        reporters=reporters,
        rosters=rosters,
        panels=panels,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = run(5)
    assert result == run(9)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "24 science preparations and 24 delayed inquiries agree at both physical collars."
    )
