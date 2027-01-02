"""Prepare 6369 privately and force a closing issue. See SECOND_DIAL.md."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_second_dial.py"))
Y, B = 6118, 6369


def acquire(withhold=False):
    sys.path.insert(0, str(A["LAW"]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    sink, links, hand, book, paths, jobs = A["experiments"]()
    assert (
        sha256((HERE / "CLOSING_ISSUE_PLAN.md").read_bytes()).hexdigest()
        == A["CLOSURE"]
    )
    joint = {732: 8192, 2124: 8192}
    data = []
    for rev in False, True:
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert op.sink == sink and all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        base = reserve(Settlement(op).advance(), joint)
        advance_reserved(base, joint)
        assert all(
            base.stock[u] == 1
            and base.credit[u] == sum(book[u][3:])
            and list(base.sent[u]) == book[u][:3]
            for u in links
        )
        pos = base.credit + base.debit
        if withhold:
            for h in jobs:
                if h == Y:
                    continue
                v = 5873
                a = reserve(base, [h, v, v])
                advance_reserved(a, [h], limit=0)
                while a.credit[Y] == base.credit[Y]:
                    assert not a.settled
                    advance_reserved(a, limit=1)
                old = int(a.credit[v])
                advance_reserved(a, limit=1)
                assert a.credit[v] == old + 1
                start = int(a.credit[v] + a.debit[v])
                advance_reserved(a, [v, v])
                assert a.settled and not a.remaining and a.funding_log[v, start] == (2,)
                data.append(
                    [rev, h, *[a.words(q)[pos[q] :].tobytes().hex() for q in (Y, v)]]
                )
            print("Reversed priority", rev, len(data), flush=True)
            continue
        for h, n in jobs.items():
            p = paths[h]
            for j, i in enumerate((t for t, u in enumerate(p) if t and u == Y), 1):
                k = j - 1 + (h == Y)
                v = A["helper"](links, h, j)
                assert p[:i].count(B) == (k + 1) // 3
                earlier = None
                for extra in range(3):
                    a = reserve(base, [h, Y, v, v] + [B] * extra)
                    advance_reserved(a, [h], limit=0)
                    inputs = []
                    for src, dst in zip(p[:i], p[1 : i + 1], strict=True):
                        assert a.stock[src] == 2 and links[src][a.hand[src]] == dst
                        if dst == Y:
                            inputs.append(
                                [
                                    src,
                                    int(a.mask[src]),
                                    *a.known[src].tolist(),
                                    *a.page[src].tolist(),
                                ]
                            )
                        visits = 1 + int(a.progress[0] % 2 != src % 2)
                        advance_reserved(
                            a, [B] * extra if src == B else [], limit=visits
                        )
                        assert a.stock[src] == 1 and a.stock[dst] == 2
                    journal = list(a.journal(Y))
                    if earlier is None:
                        earlier = (journal, inputs)
                    assert earlier == (journal, inputs)

                    def words():
                        return [a.words(q)[pos[q] :].tobytes().hex() for q in (Y, B, v)]

                    before = words()
                    old = int(a.credit[v])
                    advance_reserved(a, [Y], limit=1)
                    assert a.credit[v] == old + 1
                    funding = [v, v]
                    if k < 2:
                        assert a.credit[B] == base.credit[B] + 1
                        funding += [B] * extra
                    advance_reserved(a, funding)
                    assert a.settled and not a.remaining
                    if extra:
                        assert a.funding_log[B, int(pos[B]) + 1] == (extra,)
                    data.append([rev, h, j, extra, before, inputs, words()])
            assert j == n
            if len(data) % 30 == 0:
                print("Cases", len(data), flush=True)
        print("Reversed priority", rev, len(data), flush=True)
    return data


if __name__ == "__main__":
    withholding = "--withhold" in sys.argv[1:]
    if withholding:
        sys.argv.remove("--withhold")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the missing archive.")
    raw = json.dumps(acquire(withholding), separators=(",", ":")).encode()
    file = HERE / ("helper_alone.json.gz" if withholding else "relay_dial.json.gz")
    if sys.argv[1:]:
        with file.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())
