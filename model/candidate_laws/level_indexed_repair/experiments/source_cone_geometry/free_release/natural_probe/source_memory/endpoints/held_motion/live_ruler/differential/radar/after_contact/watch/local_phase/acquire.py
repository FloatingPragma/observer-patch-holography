"""Put a separately funded pulse through two incoming apertures at observer 316."""

from collections import deque
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
WATCH = run_path(str(HERE.parent / "acquire.py"))
LIVE, CLOCK, N = (WATCH[k] for k in ("LIVE", "CLOCK", "N"))
K, R, H = 560, 316, 258


def routes(chart):
    order = {K: None}
    queue = deque([K])
    while queue:
        u = queue.popleft()
        for v in sorted(chart[u][0]):
            if v in chart and v not in order:
                order[v] = u
                queue.append(v)
    answer = []
    for tip in (307, 319):
        rev = [tip]
        while rev[-1] != K:
            rev.append(order[rev[-1]])
        chain = rev[::-1] + [R]
        assert len(chain) == 13
        answer.append(chain)
    return answer


def expose(bank, chart, enabled, science):
    parent = {}
    for path in enabled:
        for u, v in zip(path[:-2], path[1:-1], strict=True):
            assert v not in parent or parent[v] == u
            parent[v] = u
    starting = {h: 3 for h in {*parent, K, H}}
    child = N["reserve"](bank, starting)
    child.mask[:] &= 24
    grants = {}
    if enabled:
        child.mask[K] |= 2
        grants[K] = 3
    if science:
        child.mask[H] |= 1
        grants[H] = 1
    N["advance_reserved"](child, grants, limit=0)
    triggers = []
    # An acquisition guard covers the two enrolled free events. The output
    # only uses paired journal entries and the observers' receipt counts.
    for _ in range(18):
        if child.settled:
            break
        old = {h: int(child.debit[h] + child.credit[h]) for h in parent}
        child.advance(limit=1)
        for h, last in old.items():
            op = 3 + chart[h][1].index(parent[h])
            if any(w % 8 == op and w & 16 for w in child.words(h)[last:]):
                triggers.append([h, int(child.debit[h]), int(child.credit[h])])
                del parent[h]
                N["advance_reserved"](child, {h: 3}, limit=0)
    assert not parent
    return dict(words=LIVE["pages"](bank, child, chart), triggers=triggers)


def run():
    chart, _, _, specimens = CLOCK["specimens"](2)
    bank = LIVE["purchase"](specimens["direct"][2], {268: 1})
    paths = routes(chart)
    tests = [
        ("bare", [], True),
        ("both", paths, True),
        ("pilot", paths, False),
        ("left", paths[:1], True),
        ("right", paths[1:], True),
    ]
    return dict(paths=paths, shots={k: expose(bank, chart, p, s) for k, p, s in tests})


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions")
    CLOCK["LAB"]["archive"](HERE / "marks.json.gz", run(), bool(sys.argv[1:]))
