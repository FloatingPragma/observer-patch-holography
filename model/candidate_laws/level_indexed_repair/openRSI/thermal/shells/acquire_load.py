"""Native empty-load experiment on opening 1477. See WORK_LOAD.md."""

from collections import deque
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PLAN = "04af402be9bd52b788e6a0ca6f2bffb8886d695c207f06d456f6c92caf058d9f"
TRIALS = (
    (9, "blank"),
    (9, "north"),
    (9, "inside"),
    (9, "low"),
    (7, "north"),
    (7, "inside"),
)


def forecast():
    text = (HERE / "WORK_LOAD.md").read_bytes().partition(b"\n## Results")[0]
    assert sha256(text.rstrip() + b"\n").hexdigest() == PLAN


def setup():
    R = run_path(str(HERE / "radial.py"))
    p = run_path(str(HERE / "acquire_profiles.py"))
    sink, links, hand, _, _ = R["read"]()
    _, _, centres, cases = p["design"](R["G"], links)
    inner = centres | {v for u in centres for v in links[u]}
    depth = dict.fromkeys(inner, 0)
    queue = deque(inner)
    while queue:
        u = queue.popleft()
        for v in links[u]:
            if v in links and v not in depth:
                depth[v] = depth[u] + 1
                queue.append(v)
    assert len(inner) == 145 and depth.keys() == links.keys()
    arrays = {r: {u for u in links if u % 2 == 0 and 0 < depth[u] <= r} for r in (7, 9)}
    north = p["funding"](links, centres, cases["north"], False)
    low = north.copy()
    low[1739] -= 1
    inside = low.copy()
    inside[1574] = inside.get(1574, 0) + 1
    return (
        sink,
        links,
        hand,
        inner,
        arrays,
        {"blank": {}, "north": north, "low": low, "inside": inside},
    )


def capture():
    forecast()
    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from opening import prepare
    from engine import Settlement

    sink, links, hand, _, arrays, menu = setup()
    chain = run_path(str(HERE / "acquire_843.py"))["payment_chain"]
    results = []
    for rev in (False, True):
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert a.sink == sink
        assert all(list(a.near[u]) == links[u] and a.hand[u] == hand[u] for u in links)
        for back in (False, True):
            rows = []
            for radius, name in TRIALS:
                seats = sorted(arrays[radius])
                stock = a.stock.copy()
                stock[seats] = 0
                b = Settlement(replace(a, stock=stock))
                b.advance(reverse=back)
                assert b.settled and not len(b.tape)
                if menu[name]:
                    b = reserve(b, menu[name])
                    advance_reserved(b, menu[name], reverse=back)
                    assert b.settled and not b.remaining
                before = b.credit + b.debit
                b = reserve(b, seats)
                advance_reserved(b, seats, reverse=back)
                assert (
                    b.settled
                    and not b.remaining
                    and all(b.stock[u] == 1 for u in links)
                )
                books = [
                    [u, int(before[u]), b.words(u).tobytes().hex()]
                    for u in links
                    if b.credit[u] or b.debit[u]
                ]
                held = []
                for _ in range(4):
                    start = b.credit + b.debit
                    b = reserve(b, {1360: 1})
                    advance_reserved(b, {1360: 1}, reverse=back)
                    assert b.settled and not b.remaining
                    held.append(chain(b, start, 1360))
                rows.append([radius, name, books, held])
                print(rev, back, radius, name, list(map(len, held)), flush=True)
            if back:
                assert results[-1] == [rev, rows]
            else:
                results.append([rev, rows])
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "load.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
