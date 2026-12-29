"""Ordinary service with the receiver and its neighbour as the two clock readers."""

import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
engine = runpy.run_path(str(HERE / "credits.py"))
experiment = runpy.run_path(str(HERE / "exchange.py"))
law = engine["whole"]


def grant(parent, ids, funding):
    """Admit on a copy, before service resumes."""
    batch = [ids[u] for u in funding]
    child = law.reserve(parent, batch)
    return law.advance_reserved(child, batch, limit=0)


def through(bank, station, length):
    """Stop when the reader has recorded the requested prefix, or at clearance."""
    while bank.words(station).size < length and not bank.settled:
        bank.advance(limit=1)
    return bank.words(station).size >= length


def report(bank, ids, roster):
    row = engine["reports"](bank, ids, roster)
    grants = {}
    for u in row[0]:
        for event in bank.journal(ids[u]):
            if "grantsSincePrevious" in event:
                grants.setdefault(u, []).append([event["previous"], event["grantsSincePrevious"]])
    return row + [grants]


def ask(start, ids, names, roster, singles):
    d = names[32676953]
    i = ids[d]
    if not through(start, i, 4):
        return {"miss": report(start, ids, roster)}
    words = start.words(i)
    if min(words[:2]) < 3 or max(words[2:4]) >= 3:
        return {"miss": report(start.advance(), ids, roster)}
    assert words.size == 4
    local = grant(start, ids, [d, d]).advance()
    start.advance()
    after = grant(start, ids, [d, d]).advance()
    assert start.settled and local.settled and after.settled
    data = {"none": report(start, ids, roster), "local": report(local, ids, roster),
            "after": report(after, ids, roster)}
    for u in sorted(singles):
        single = grant(start, ids, [u]).advance()
        assert single.settled
        data[str(u)] = report(single, ids, roster)
    return data


def run(width):
    data = {}
    rosters = [{}, {}]
    for priority, roster in enumerate(rosters):
        mesh, raw_ids, _ = engine["native"]["assemble"](width, priority, False)
        for key, names, edges, empty, trials in experiment["mounts"]():
            x, u, b, t, d = (names[i] for i in (32674364, 32674367, 32674360, 32676958, 32676953))
            pair = (t, d)
            near = experiment["study"]["ball"](d, 2)
            cases = data[f"{key}/{priority}"] = {}
            cold, ids = engine["opening"](mesh, raw_ids, names, edges, empty, pair=pair)
            for label, (prep, source) in zip(("direct", "via"), trials, strict=True):
                base = grant(cold, ids, prep).advance()
                assert base.settled
                start = grant(base, ids, source)
                cases[label] = ask(start, ids, names, roster, near)
            # Shift one grant across B's receipt from U. No remote balancing apparatus.
            guide = {i: edges[i] for i in names.values()}
            cold, ids = engine["opening"](mesh, raw_ids, names, guide, {b}, pair=pair)
            for label in ("before", "at", "late"):
                base = grant(cold, ids, [b]).advance() if label == "before" else cold
                start = grant(base, ids, [x])
                assert through(start, ids[b], 1)
                slot = int(start.words(ids[b])[0])
                assert 3 <= slot < 6 and start.priority[ids[b], slot - 3] == ids[u]
                start = grant(start, ids, [x, b] if label == "at" else [x])
                if label == "late":
                    # X issues to V in the same lane as B. Miss B's first opportunity.
                    assert through(start, ids[x], 4)
                    assert start.words(ids[b]).size == 1
                    start = grant(start, ids, [b])
                cases[label] = ask(start, ids, names, roster, ())
    return dict(data=data, rosters=rosters)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    data = run(4)
    assert len(data["data"]) == 6 and data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "echo.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both reader clocks and local funding reports reproduced on two collars.")
