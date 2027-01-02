"""Date the same local prefix at two prepared receivers. See TWO_PILOTS_PLAN.md."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_twelve.py"))
LAW = A["LAW"]
Y, B = A["Y"], A["B"]
PLAN = "fad040ce30b9816e188588d3a8cdfb65285a135ca2b1c093a766d3aea6f717ac"
SHORT = [Y, 5877, 6122, 5879, 6124, 5881, 6126]
APPARATUS = [
    (5881, 6377, SHORT, 10),
    (6381, 6385, SHORT + [5885, 6130, 5889, 6134], 12),
]


BOTH = "8154faf6d2dfde465796731d3dbd32f1b7fc7282f40e95677ba0fd7e467d0ed9"
ROUTE = [
    Y,
    5873,
    5632,
    5397,
    5628,
    5393,
    5626,
    5391,
    5624,
    5865,
    6108,
    5863,
    6106,
    5861,
    6104,
    5859,
    6102,
    5857,
    6100,
]
TOGETHER = [(5383, 6351, ROUTE, 18), (5865, 6359, ROUTE[:11], 14)]


def trials(both=False):
    if both:
        assert sha256((HERE / "JOINT_REPORT_PLAN.md").read_bytes()).hexdigest() == BOTH
        for n in (72, 108):
            yield n, 0, 0, False
            for h, _ in A["TRIALS"]:
                for j in (3, 4):
                    for enabled in (True, False):
                        yield n, h, j, enabled
        return
    assert sha256((HERE / "TWO_PILOTS_PLAN.md").read_bytes()).hexdigest() == PLAN
    for n in (72, 108):
        yield n, 0, 0, False
        for h, last in A["TRIALS"]:
            yield n, h, 0, False
            for j in range(1, last + 1):
                yield n, h, j, True
            yield n, h, 3, False


def exposure(ready, route, K, n, h, j, drive, back, both, cutoff, gate=False):
    import numpy as np
    from continuation import reserve, advance_reserved

    launch = Counter({K: n})
    if h:
        launch[h] = 1
    relays = dict(zip(route[1:-1], route[:-2], strict=True)) if j else {}
    budget = launch.copy()
    if h:
        budget[B] = 2
    if both and j:
        if not drive:
            relays = {5873: Y}
        budget[Y] = 1
    elif drive:
        budget[Y] = 2
    for u in relays:
        budget[u] += 2
    a = reserve(ready, budget)
    size = ready.debit + ready.credit
    if gate and h == 6114:
        advance_reserved(a, [h], limit=0, reverse=back)
        while a.credit[5873] == ready.credit[5873]:
            assert not a.settled
            advance_reserved(a, limit=1, reverse=back)
        assert a.a.priority[5873, a.words(5873)[-1] - 251] == h
        advance_reserved(a, {K: n}, limit=0, reverse=back)
    else:
        advance_reserved(a, launch, limit=0, reverse=back)
    cuts = []
    inputs = []
    report = None
    P = route[-1]
    received = []
    countK = 0
    while a.remaining or h and report is None or both and countK < cutoff:
        assert not a.settled
        old = int(a.credit[Y] + a.debit[Y])
        prev = {
            u: [u, int(a.mask[u]), *a.known[u].tolist(), *a.page[u].tolist()]
            for u in a.a.near[Y]
        }
        if both and countK < cutoff:
            index = int(a.credit[P] + a.debit[P])
            signals = {
                u: [u, int(a.mask[u]), *a.known[u].tolist(), *a.page[u].tolist()]
                for u in a.a.near[P]
            }
        advance_reserved(a, limit=1, reverse=back)
        if both and countK < cutoff:
            for item in a.words(P)[index:]:
                if item >= 251:
                    src = a.a.priority[P, item - 251]
                    received.append(list(map(int, signals[src])))
                    countK += int(src == K)
        for x in a.words(Y)[old:]:
            if x >= 251:
                u = a.a.priority[Y, x - 251]
                inputs.append(list(map(int, prev[u])))
        if h and report is None and len(inputs) >= (j or 3):
            report = inputs.copy()
            assert len(report) == (j or 3)
        for u in sorted(list(a.remaining)):
            need = a.remaining[u]
            assert need == (1 if both and u == Y else 2)
            if u == B:
                fire = a.credit[u] > ready.credit[u]
            elif u == Y:
                fire = len(inputs) >= j
            else:
                src = relays[u]
                count = sum(
                    int(a.a.priority[u, x - 251] == src)
                    for x in a.words(u)[size[u] :]
                    if x >= 251
                )
                fire = count >= (
                    2 if (u in (5873, 5632) if both else u == 5877 and j == 4) else 1
                )
            if fire:
                cut = int(a.credit[u] + a.debit[u])
                advance_reserved(a, [u] * need, limit=0, reverse=back)
                assert a.funding_log[u, cut] == (need,)
                cuts.append([u, cut - int(size[u])])
    advance_reserved(a, reverse=back)
    assert a.settled and not a.remaining
    words = [
        [int(u), a.words(u)[size[u] :].tobytes().hex()]
        for u in np.flatnonzero(a.credit + a.debit > size)
        if u != a.a.sink
    ]
    return [n, h, j, drive, cuts, report, words] + ([received] if both else [])


def launches(ready, K, route, back, cutoff):
    import numpy as np
    from continuation import reserve, advance_reserved
    from engine import FIELDS

    assert sha256((HERE / "LAUNCH_PLAN.md").read_bytes()).hexdigest() == (
        "5b9293d2f9bed92e1b16fbcf92b44264fb17eb4a6b58612007f165b112fbfd96"
    )
    copies = []
    for first, last in ((6398, 6179), (6179, 6398)):
        r = ready
        for u in (first, last):
            assert r.a.near[u, r.hand[u]] == r.a.sink
            r = reserve(r, [u])
            advance_reserved(r, [u], reverse=back)
            assert r.settled and not r.remaining
        assert r.progress[0] % 2 == 1 - last % 2
        copies.append(r)
    a, b = copies
    for key in FIELDS:
        if key != "progress":
            assert np.array_equal(getattr(a, key), getattr(b, key)), key
    assert a.funding_log == b.funding_log
    result = []
    for r in copies:
        single = [5873, Y]
        c = reserve(r, single)
        advance_reserved(c, single, reverse=back)
        size = r.credit + r.debit
        first = [[u, c.words(u)[size[u] :].tobytes().hex()] for u in single]
        # A gated run differs in grant instructions only for 6114.
        tests = [
            exposure(r, route, K, *case, back, True, cutoff, gate)
            for gate in (False, True)
            for case in trials(True)
            if not gate or case[1] == 6114
        ]
        result.append([first, tests])
    return result


def collect(both=False, phase=False):
    sys.path.insert(0, str(LAW))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    sink, links, hand, book, *_ = A["data"]()
    chain = run_path(str(HERE / "acquire_843.py"))["payment_chain"]
    joint = {732: 8192, 2124: 8192}
    archive = []
    for rev in False, True:
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert op.sink == sink and all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        for back in False, True:
            base = reserve(Settlement(op).advance(reverse=back), joint)
            advance_reserved(base, joint, reverse=back)
            assert base.settled and not base.remaining
            assert all(
                base.stock[u] == 1
                and base.credit[u] == sum(book[u][3:])
                and list(base.sent[u]) == book[u][:3]
                for u in links
            )
            source = reserve(base, [5626])
            advance_reserved(source, [5626], reverse=back)
            assert source.settled and not source.remaining
            panel = []
            for v, K, route, cutoff in TOGETHER if both else APPARATUS:
                assert all(y in links[x] for x, y in pairwise(route))
                ready = reserve(source, [v])
                advance_reserved(ready, [v], reverse=back)
                assert ready.settled and not ready.remaining
                assert list(ready.journal(Y)) == list(base.journal(Y))
                p = chain(ready, source.credit + source.debit, v)
                if phase:
                    panel = launches(ready, K, route, back, cutoff)
                    print("launch", rev, back, flush=True)
                    break
                tests = [
                    exposure(ready, route, K, *case, back, both, cutoff)
                    for case in trials(both)
                ]
                panel.append([v, p, tests])
                print(
                    "Reversed priority",
                    rev,
                    "backwards",
                    back,
                    route[-1],
                    len(tests),
                    flush=True,
                )
            if back:
                assert panel == archive[-1]
            else:
                archive.append(panel)
    return archive


if __name__ == "__main__":
    phase = "--launch" in sys.argv[1:]
    if phase:
        sys.argv.remove("--launch")
    both = "--joint" in sys.argv[1:]
    if both:
        sys.argv.remove("--joint")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(collect(both or phase, phase), separators=(",", ":")).encode()
    file = HERE / (
        "launch.json.gz"
        if phase
        else "joint_report.json.gz"
        if both
        else "two_pilots.json.gz"
    )
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())
