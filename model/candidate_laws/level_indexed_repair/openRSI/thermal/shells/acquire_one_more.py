"""One extra arrival at 6118, checked at both priorities and traversals."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_second_dial.py"))
PLAN = "98373fce922834e83848db4e9526ab21d1e0ae7289d4d2040e8d6042684b6682"
Y, B = 6118, 6369


def cases():
    assert sha256((HERE / "ONE_MORE_PLAN.md").read_bytes()).hexdigest() == PLAN
    return [
        (Y, 0, False),
        (Y, 1, False),
        (Y, 2, False),
        (Y, 2, True),
        (5636, 2, False),
        (5636, 2, True),
    ]


def extension():
    assert (
        sha256((HERE / "ALL_STOPS_PLAN.md").read_bytes()).hexdigest()
        == "10b0fe75798215b487b6616e8187dc64168b61c5552139c9455c1e4b59b4bba0"
    )
    return [
        (h, 2, j)
        for h, probes in [
            (6118, (0, 5, 6, 7)),
            (5636, (0, 6)),
            (5873, (0, 6, 7)),
            (5877, (0, 6)),
            (6114, (0, 2)),
        ]
        for j in probes
    ]


def collect(extend=False):
    sys.path.insert(0, str(A["LAW"]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    sink, links, hand, book, *_ = A["experiments"]()
    data = []
    for rev in False, True:
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert op.sink == sink and all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        joint = {732: 8192, 2124: 8192}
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
            pos = base.credit + base.debit
            panel = []
            for h, e, probe in extension() if extend else cases():
                j = (probe or 5) if extend else 5
                v = A["helper"](links, h, j)
                a = reserve(base, [h] + [B] * e + ([Y, v, v] if probe else []))
                advance_reserved(a, [h], limit=0, reverse=back)

                def wait(u, target):
                    while a.credit[u] < target:
                        assert not a.settled
                        advance_reserved(a, limit=1, reverse=back)
                    assert a.credit[u] == target

                during = probe and j - 1 + (h == Y) < 2
                if not during:
                    wait(B, int(base.credit[B]) + 1)
                    advance_reserved(a, [B] * e, limit=0, reverse=back)
                if probe:
                    wait(Y, 69 + j)
                    cut = int(a.debit[Y] + a.credit[Y])
                    assert cut == pos[Y] + 2 * j - 1 + (h == Y)
                    old = int(a.credit[v])
                    advance_reserved(a, [Y], limit=1, reverse=back)
                    assert a.credit[v] == old + 1
                    start = int(a.debit[v] + a.credit[v])
                    if during:
                        assert a.credit[B] == base.credit[B] + 1
                    advance_reserved(
                        a, [v, v] + ([B] * e if during else []), reverse=back
                    )
                    assert a.funding_log[Y, cut] == (1,) and a.funding_log[
                        v, start
                    ] == (2,)
                else:
                    advance_reserved(a, reverse=back)
                assert a.settled and not a.remaining
                if e:
                    assert a.funding_log[B, int(pos[B]) + 1] == (e,)
                panel.append(
                    [
                        h,
                        e,
                        probe,
                        *[a.words(u)[pos[u] :].tobytes().hex() for u in (Y, B, v)],
                    ]
                )
            if back:
                assert panel == data[-1]
            else:
                data.append(panel)
            print("Reversed priority", rev, "backwards", back, len(panel), flush=True)
    return data


if __name__ == "__main__":
    extend = "--all" in sys.argv[1:]
    if extend:
        sys.argv.remove("--all")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the missing archive.")
    raw = json.dumps(collect(extend), separators=(",", ":")).encode()
    file = HERE / ("all_stops.json.gz" if extend else "one_more.json.gz")
    if sys.argv[1:]:
        with file.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())
