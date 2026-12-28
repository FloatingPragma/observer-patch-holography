"""Calibrate symmetric work on retained signed targets under two local transfers."""

import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
TARGET = runpy.run_path(str(HERE.parent / "target_sign/acquire.py"))
lab, sphere = TARGET["lab"], TARGET["sphere"]
U, F, W = (TARGET[name] for name in ("U", "F", "W"))
MARK = next(u for u in sphere.chart(W) if u != U)


def issue(bank, ids, actor, number, *, allow_refusal=False):
    before = lab["counts"](bank)
    status = []
    for _ in range(number):
        result = int(lab["mounted"](bank, [ids[actor]]))
        assert result == 0 or (allow_refusal and result == 8)
        status.append(result)
    return {"status": status, "books": lab["delta"](bank, before)}


def take(start, ids, side, change):
    # A full turn of either counterparty sends exactly one unit back to U.
    funds = {ids[F]: 6, ids[W]: 6, ids[MARK]: 7}
    bank = sphere.reserve(start, funds)
    sphere.advance_reserved(bank, funds, limit=0)
    outgoing = issue(bank, ids, U, 2)
    returns = [
        issue(bank, ids, actor, 3 * (1 + (actor == side) * change)) for actor in (F, W)
    ]
    fork = sphere.reserve(bank, [])
    capacity = issue(fork, ids, U, 6, allow_refusal=True)
    bracket = [
        issue(bank, ids, MARK, 3),
        issue(bank, ids, U, 3, allow_refusal=True),
        issue(bank, ids, MARK, 3),
    ]
    return dict(outgoing=outgoing, returns=returns, capacity=capacity, bracket=bracket)


def run(width):
    prior = json.loads(
        gzip.decompress((HERE.parent / "target_sign/books.json.gz").read_bytes())
    )
    original = json.loads(
        gzip.decompress((HERE.parent / "recurring_charge/books.json.gz").read_bytes())
    )
    people = original["reporters"]
    records, rosters = {}, []
    for priority in (0, 1):
        bare, ids, roster = lab["apparatus"](width, priority, False, people)
        reverse = {i: u for u, i in ids.items()}
        for actor in (U, F, W, MARK):
            for u in (actor, *sphere.chart(actor)):
                outgoing = list(sphere.chart(u))
                incoming = [reverse[int(i)] for i in bare.priority[ids[u]] if i >= 0]
                assert set(incoming) == {
                    v for v in outgoing if not sphere.drain(v // 2)
                }
                assert roster.setdefault(str(u), [outgoing, incoming]) == [
                    outgoing,
                    incoming,
                ]
                if u == actor:
                    assert all(
                        bare.near[ids[u], j] == ids[v] for j, v in enumerate(outgoing)
                    )
        for k in range(3):
            start, prefix = TARGET["take"](bare, ids, people, "live", k, 0, retain=True)
            earlier = prior[f"{priority}/live/{k}/0"]
            assert prefix == {key: earlier[key] for key in prefix}
            records[f"{priority}/{k}"] = {
                f"{actor}/{change}": take(start, ids, actor, change)
                for actor in (F, W)
                for change in (-1, 0, 1)
            }
        rosters.append(roster)
    return dict(target=U, axes=[F, W], marker=MARK, records=records, rosters=rosters)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record creates a missing archive.")
    result = run(5)
    assert result == run(9)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "36 two-contact work assays and 36 bracketed threshold comparisons reproduced."
    )
