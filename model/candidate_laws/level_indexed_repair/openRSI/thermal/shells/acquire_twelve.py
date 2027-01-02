"""Native clearance, two matched trials and the four return comparisons."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
M = run_path(str(HERE / "one_more.py"))
E = M["R"]["LAB"]
PLAN = "0654a28e3b953af95e890f8fcb013dc88f4e7a330848443943fe7869d385e712"
Y, B = 6118, 6369
CENTRES = (5877, Y, 5873, 6114)
TRIALS = ((5873, 4), (6114, 3))


def data():
    assert sha256((HERE / "TWELVE_PLAN.md").read_bytes()).hexdigest() == PLAN
    sink, links, hand, book, paths, jobs = M["A"]["A"]["experiments"]()
    return sink, links, hand, book, paths, jobs


def collect():
    sys.path.insert(0, str(LAW))
    from continuation import reserve, advance_reserved
    from opening import prepare
    from engine import Settlement

    chain = run_path(str(HERE / "acquire_843.py"))["payment_chain"]
    sink, links, hand, book, *_ = data()
    joint = {732: 8192, 2124: 8192}
    all_rows = []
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
            ready = reserve(base, [5626])
            advance_reserved(ready, [5626], reverse=back)
            assert ready.settled and not ready.remaining
            primer = chain(ready, base.debit + base.credit, 5626)
            assert Y not in primer and B not in primer
            size = ready.debit + ready.credit
            start = {u: int(ready.hand[u]) for u in links}
            echoes = []
            for u in CENTRES:
                vs = links[u]
                for case, amount in E["grants"](u, links, start):
                    a = reserve(ready, {u: 3, **amount})
                    advance_reserved(a, {u: 3}, limit=1, reverse=back)
                    if a.debit[u] == ready.debit[u]:
                        advance_reserved(a, limit=1, reverse=back)
                    assert a.debit[u] == ready.debit[u] + 3 and all(
                        a.credit[v] == ready.credit[v] + 1 for v in vs
                    )
                    advance_reserved(a, amount, limit=1, reverse=back)
                    assert not a.remaining
                    around = [a.words(v)[size[v] :].tobytes().hex() for v in vs]
                    advance_reserved(a, limit=1, reverse=back)
                    w = a.words(u)[size[u] :].tobytes()
                    i = next(i for i, b in enumerate(w) if i >= 3 and b < 251)
                    echoes.append(
                        [u, case, list(amount.values()), w[: i + 1].hex(), around]
                    )
            tests = []
            first = None
            for h, j in TRIALS:
                v = M["A"]["A"]["helper"](links, h, j)
                for extra in range(3):
                    for paid in False, True:
                        a = reserve(
                            ready, [h] + [B] * extra + ([Y, v, v] if paid else [])
                        )
                        advance_reserved(a, [h], limit=0, reverse=back)
                        report = []
                        route = [h]
                        u = h
                        while a.credit[Y] < ready.credit[Y] + j:
                            assert a.stock[u] == 2 and not a.settled
                            target = links[u][a.hand[u]]
                            assert target != sink
                            report.append(
                                [
                                    u,
                                    int(a.mask[u]),
                                    *a.known[u].tolist(),
                                    *a.page[u].tolist(),
                                ]
                            )
                            if u == B:
                                assert a.credit[B] == ready.credit[B] + 1
                            visits = 1 + int(a.progress[0] % 2 != u % 2)
                            advance_reserved(
                                a,
                                [B] * extra if u == B else [],
                                limit=visits,
                                reverse=back,
                            )
                            assert a.stock[target] == 2 and a.stock[u] == 1
                            route.append(target)
                            if target == Y and a.credit[Y] == ready.credit[Y] + 1:
                                current = list(a.journal(Y)), report[-1]
                                if first is None:
                                    first = current
                                assert current == first
                            u = target
                        if extra:
                            assert a.funding_log[B, int(size[B]) + 1] == (extra,)
                        cut = int(a.credit[Y] + a.debit[Y])
                        assert cut == size[Y] + 2 * j - 1 and u == Y
                        before = [
                            [w, a.words(w)[size[w] :].tobytes().hex()]
                            for w in sorted(set(route))
                        ]
                        if paid:
                            old = int(a.credit[v])
                            advance_reserved(a, [Y], limit=1, reverse=back)
                            assert a.credit[v] == old + 1
                            pos = int(a.debit[v] + a.credit[v])
                            advance_reserved(a, [v, v], reverse=back)
                            assert a.funding_log[Y, cut] == (1,) and a.funding_log[
                                v, pos
                            ] == (2,)
                        else:
                            advance_reserved(a, reverse=back)
                        assert a.settled and not a.remaining
                        tests.append(
                            [
                                h,
                                j,
                                extra,
                                paid,
                                route,
                                report,
                                before,
                                [
                                    a.words(w)[size[w] :].tobytes().hex()
                                    for w in (Y, B, v)
                                ],
                            ]
                        )
            panel = [primer, echoes, tests]
            if back:
                assert panel == all_rows[-1]
            else:
                all_rows.append(panel)
            print(
                "Reversed priority",
                rev,
                "backwards",
                back,
                len(echoes),
                len(tests),
                flush=True,
            )
    return all_rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(collect(), separators=(",", ":")).encode()
    file = HERE / "twelve.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())
