"""Repeat the sixteenth native release with the past held fixed and tested vacancies."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE.parent / "read.py"))
load = READER["load"]
flight = READER["flight"]


def continue_copy(parent, loc, source, marks):
    """Retain the old books; size their extensions from the independent post-cut queue."""
    from dataclasses import replace
    from continuation import reserve, advance_reserved
    from engine import totals
    import numpy as np

    h = loc(source)
    copy = reserve(parent, [h])
    opening = parent.stock.copy()
    opening[h] += 1
    final, doors, new = totals(replace(copy.a, stock=opening, hand=parent.hand.copy()))
    copy.expected = final, doors, parent.sent + new
    received = np.zeros_like(parent.credit)
    np.add.at(received, copy.near.ravel(), new.ravel())
    received[copy.a.sink] = 0
    prefix = parent.debit + parent.credit
    sizes = prefix + received + new.sum(axis=1)
    copy.start = np.r_[np.int64(0), np.cumsum(sizes)]
    copy.tape = np.zeros(int(copy.start[-1]), dtype=np.uint8)
    for k in np.flatnonzero(prefix):
        copy.tape[copy.start[k] : copy.start[k] + prefix[k]] = parent.words(k)
    for u, tag in marks.items():
        assert copy.mask[loc(u)] == 0
        copy.mask[loc(u)] = tag
    advance_reserved(copy, [h])
    assert copy.settled
    words = {}
    for k in np.flatnonzero(copy.debit + copy.credit != prefix):
        u = 2 * copy.a.names[k // 2] + int(k % 2)
        raw = copy.words(k)
        assert np.array_equal(raw[: prefix[k]], parent.words(k))
        words[str(u)] = raw[prefix[k] :].tobytes().hex()
    return dict(
        words=words, loss=int(copy.stock[copy.a.sink] - parent.stock[parent.a.sink])
    )


def acquire(width):
    import numpy as np

    lab = run_path(str(HERE.parent / "acquire.py"))
    rig = lab["RIG"]["prepare"](width)
    from continuation import reserve

    a, b, c = rig["homes"]
    rad = load("radar.json.gz")
    survey = load("../books.json.gz")
    history = rad["rows"]["02"]
    w = history["w"]
    original, _ = rig["source_bank"](rig["sources"]["02"])
    for n in range(1, 5):
        old = original
        for u in rig["groups"][-1]:
            original = rig["fund"](original, [u])
        assert rig["words"](old, original) == survey["cases"]["02"]["exterior"][str(n)]
    loc = rig["loc"]
    roster = {}
    collectors = set()
    detector = lab["instrument"](rig, roster, collectors)
    for run in history["flights"][:15]:
        original, fresh = detector(original, w, 1, {})
        assert fresh == run["plain"]
    past = {
        str(u): [int(original.credit[loc(u)]), int(original.debit[loc(u)])]
        for u in (w, a, b, c)
    }
    assert past == history["flights"][15]["clock"]
    rows = {}
    for name, hold in (("full", ()), ("noB", (b,)), ("noC", (c,)), ("neither", (b, c))):
        child = reserve(original, [])
        for u in hold:
            assert child.stock[loc(u)] == 1
            child.stock[loc(u)] -= 1
            child.stock[child.a.sink] += 1
        assert np.array_equal(child.hand, original.hand) and np.array_equal(
            child.progress, original.progress
        )
        assert np.array_equal(child.credit, original.credit) and np.array_equal(
            child.debit, original.debit
        )
        assert all(
            np.array_equal(child.words(int(k)), original.words(int(k)))
            for k in np.flatnonzero(original.credit + original.debit)
        )
        rows[name] = dict(prices=[rig["price"](child, u) for u in (b, c)], shots={})
        for key, marks in (
            ("plain", {}),
            ("fresh", {w: 16, b: 2, c: 4}),
            ("swapped", {w: 16, b: 4, c: 2}),
        ):
            snap = continue_copy(child, loc, w, marks)
            rows[name]["shots"][key] = snap
    return dict(clock=past, rows=rows)


def verify(data):
    rad = load("radar.json.gz")
    history = rad["rows"]["02"]
    ref = history["flights"][15]
    w = history["w"]
    _, b, c = rad["homes"]
    survey = load("../books.json.gz")
    assert data["clock"] == ref["clock"] and data["clock"][str(w)] == [26, 44]
    for arm, hold in (("full", ()), ("noB", (b,)), ("noC", (c,)), ("neither", (b, c))):
        row = data["rows"][arm]
        for u, (price, raw) in zip((b, c), row["prices"], strict=True):
            assert price == 1 + int(u in hold)
            assert len(flight(u, dict(words=raw, loss=0), survey["rosters"], [])) == 1
        for k, shot in row["shots"].items():
            run = flight(w, shot, rad["roster"], rad["collector"])
            all_edges = flight(w, ref[k], rad["roster"], rad["collector"])
            stop = next(
                (j for j, (_, v, t) in enumerate(all_edges, 1) if v in hold),
                len(all_edges),
            )
            assert (
                run == all_edges[:stop]
                and len(run) == {"noB": 27, "neither": 27, "noC": 55, "full": 97}[arm]
            )
            dates = list(READER["receipt_dates"](shot["words"].get(str(w), ""), 26))
            if hold:
                assert run[-1][1] in hold and shot["loss"] == 0 and not dates
                terminal = run[-1][1]
                local = list(
                    READER["receipt_dates"](
                        shot["words"][str(terminal)], data["clock"][str(terminal)][0]
                    )
                )
                assert local[-1][0] == 15
            else:
                assert shot == ref[k] and run[75][1] == w
                assert dates == [(27, 0 if k == "plain" else 22)]
    print(
        "Both present: W receives at 76. B absent: stop at B27. C alone absent: stop at C55. Both absent: stop at B27. Three label settings."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--native", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__ or args.record and not args.native:
        raise SystemExit("Use assertions and --native with --record.")
    assert (
        sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
        == "0f62ca40a71e4e241ba644958d63cc3a3941aee844f648fb19737054db7e6706"
    )
    dest = HERE / "books.json.gz"
    if args.native:
        data = acquire(14)
        assert data == acquire(18)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        if args.record:
            with dest.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(dest.read_bytes()) == raw
    verify(json.loads(gzip.decompress(dest.read_bytes())))
