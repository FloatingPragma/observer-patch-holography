"""Fresh copies for SECOND_DIAL_PLAN.md. Only --record creates the archive."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
PLAN = "e35735958becd4dbf3a2c21f2b69b8bf296cb9ecfaa96eace561385f8ea61b7d"
Y = 6118


def experiments():
    assert sha256((HERE / "SECOND_DIAL_PLAN.md").read_bytes()).hexdigest() == PLAN
    sink, links, hand, book, paths, _ = run_path(str(HERE / "first_response.py"))[
        "inputs"
    ]()
    jobs = {h: p[1:].count(Y) for h, p in paths.items() if Y in p[1:]}
    assert len(jobs) == 49 and sum(jobs.values()) == 89
    return sink, links, hand, book, paths, jobs


CLOSURE = "9c5674f5c49f31d52b2ed0c7c7595cc6a10ec36c885cea1984ccc4288c7f0c33"


def helper(links, h, j):
    first = j - 1 + (h == Y)
    return next(links[Y][k % 3] for k in (first, first + 1) if links[Y][k % 3] != 6369)


def collect(close=False):
    if close:
        assert (
            sha256((HERE / "CLOSING_ISSUE_PLAN.md").read_bytes()).hexdigest() == CLOSURE
        )

    sys.path.insert(0, str(LAW))
    from opening import prepare
    from engine import Settlement
    from continuation import reserve, advance_reserved

    sink, links, hand, book, _, jobs = experiments()
    joint = {732: 8192, 2124: 8192}
    data = []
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
            pos = int(base.credit[Y] + base.debit[Y])
            panel = []
            for h, n in jobs.items():
                plain = reserve(base, [h])
                advance_reserved(plain, [h], reverse=back)
                assert (
                    plain.settled and not plain.remaining and plain.credit[Y] == 69 + n
                )
                words = [plain.words(Y)[pos:].tobytes().hex()]
                for j in range(1, n + 1):
                    v = helper(links, h, j)
                    a = reserve(base, [h, Y, v, v] if close else [h, Y])
                    advance_reserved(a, [h], limit=0, reverse=back)
                    while a.credit[Y] < 69 + j:
                        assert not a.settled
                        advance_reserved(a, limit=1, reverse=back)
                    cut = pos + 2 * j - 1 + (h == Y)
                    assert a.credit[Y] + a.debit[Y] == cut
                    if close:
                        old = int(a.credit[v])
                        advance_reserved(a, [Y], limit=1, reverse=back)
                        assert (
                            a.credit[v] == old + 1
                            and a.debit[Y] + a.credit[Y] == cut + 2
                        )
                        where = int(a.credit[v] + a.debit[v])
                        advance_reserved(a, [v, v], reverse=back)
                        assert a.funding_log[v, where] == (2,)
                    else:
                        advance_reserved(a, [Y], reverse=back)
                    assert (
                        a.settled and not a.remaining and a.funding_log[Y, cut] == (1,)
                    )
                    line = a.words(Y)[pos:].tobytes().hex()
                    if close:
                        start = int(base.credit[v] + base.debit[v])
                        line = [line, v, a.words(v)[start:].tobytes().hex()]
                    words.append(line)
                panel.append([h, words])
            if back:
                assert data[-1] == panel
            else:
                data.append(panel)
            print(
                "Reversed priority",
                rev,
                "backwards",
                back,
                len(jobs),
                sum(jobs.values()),
                flush=True,
            )
    return data


if __name__ == "__main__":
    close = "--close" in sys.argv[1:]
    if close:
        sys.argv.remove("--close")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the missing archive.")
    raw = json.dumps(collect(close), separators=(",", ":")).encode()
    file = HERE / ("closing_issue.json.gz" if close else "second_dial.json.gz")
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())
